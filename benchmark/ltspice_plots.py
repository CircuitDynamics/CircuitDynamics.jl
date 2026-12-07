"""Plot saved, matched benchmark waveforms and timings without invoking a solver."""

from __future__ import annotations

import html
from pathlib import Path
from typing import Any

import matplotlib
import numpy as np
from matplotlib.axes import Axes
from matplotlib.figure import Figure

CASE_LABELS = {
    "native_rc": "RC",
    "native_rlc": "RLC",
    "lossy_capacitor": "Lossy capacitor (current-law backend)",
    "nonlinear_capacitor": "Nonlinear capacitor",
    "diode_diffusion": "Diode with diffusion charge",
    "transmission_line": "Full 1000-cell line",
}
JULIA, LTSPICE, KRYLOV = "#2563eb", "#ea580c", "#059669"
PROCESS, LIMIT = "#7c3aed", "#64748b"


def waveform(path: Path) -> tuple[np.ndarray, np.ndarray]:
    values = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
    if values.shape[0] < 2 or values.shape[1] < 2 or not np.isfinite(values).all():
        raise ValueError(f"invalid saved waveform: {path}")
    if np.any(np.diff(values[:, 0]) <= 0):
        raise ValueError(f"saved waveform times must be strictly increasing: {path}")
    return values[:, 0], values[:, 1:].T


def matched_waveforms(reference: Path, candidate: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    times, expected = waveform(reference)
    actual_times, actual = waveform(candidate)
    if expected.shape != actual.shape or not np.array_equal(times, actual_times):
        raise ValueError(f"saved waveform grids/shapes differ: {reference} and {candidate}")
    return times, expected, actual


def svg_panel(directory: Path, filename: str, figure: Figure, label: str) -> str:
    path = directory / filename
    figure.savefig(path, format="svg", metadata={"Date": None, "Title": label})
    text = path.read_text()
    svg = text[text.index("<svg"):]
    svg = svg.replace("<svg ", f'<svg role="img" aria-label="{html.escape(label, quote=True)}" ', 1)
    return (f'<figure>{svg}<figcaption>{html.escape(label)} '
        f'<a href="{filename}" download>Download SVG</a></figcaption></figure>')


def style_axis(axis: Axes, title: str, xlabel: str, ylabel: str) -> None:
    axis.set_title(title, loc="left", fontweight="bold")
    axis.set_xlabel(xlabel)
    axis.set_ylabel(ylabel)
    axis.grid(True, alpha=0.2)
    axis.spines[["top", "right"]].set_visible(False)


def line_plots(directory: Path, reference_directory: Path, references: dict[str, Any],
               summary: list[dict[str, Any]]) -> str:
    line = references["line"]
    times, expected, actual = matched_waveforms(
        reference_directory / "line_td.csv", directory / "ltspice_transmission_line_td.csv")
    selected = len(line["candidates"])
    candidate = line["candidates"][-1]
    _, _, reduced = matched_waveforms(
        reference_directory / "line_td.csv", reference_directory / f"line_krylov_{selected}.csv")
    if expected.shape[0] != 3:
        raise ValueError("transmission-line plots require exactly three saved probes")
    tolerance = next(row["tolerance_v"] for row in summary if row["case"] == "transmission_line")
    figure = Figure(figsize=(12, 10), layout="constrained")
    axes = figure.subplots(3, 2)
    for row, probe in enumerate(("Input", "Midpoint", "Load")):
        overlay, error = axes[row]
        overlay.plot(times * 1e9, expected[row], color=JULIA, lw=1.8, label="Julia full-order")
        overlay.plot(times * 1e9, actual[row], color=LTSPICE, lw=1.3, ls="--", label="LTspice")
        overlay.plot(times * 1e9, reduced[row], color=KRYLOV, lw=1.1, ls=":",
            label=f"Julia Krylov ({candidate['states']} states)")
        style_axis(overlay, f"{probe} voltage", "Time (ns)", "Voltage (V)")
        overlay.set_xlim(times[0] * 1e9, times[-1] * 1e9)
        overlay.legend(loc="upper right", fontsize=8)
        error.plot(times * 1e9, (actual[row] - expected[row]) * 1e3,
            color=LTSPICE, lw=1.2, label="LTspice - Julia full")
        error.plot(times * 1e9, (reduced[row] - expected[row]) * 1e3,
            color=KRYLOV, lw=1.0, ls=":", label="Krylov - Julia full")
        for sign in (-1, 1):
            error.axhline(sign * tolerance * 1e3, color=LIMIT, ls="--", lw=1,
                label="Acceptance limit" if sign == 1 else None)
        style_axis(error, f"{probe} differences", "Time (ns)", "Difference (mV)")
        error.set_xlim(times[0] * 1e9, times[-1] * 1e9)
        error.legend(loc="upper right", fontsize=8)
    return svg_panel(directory, "line_waveforms.svg", figure,
        f"{line['sections']}-cell line: all three probes and errors on the complete saved grid.")


def circuit_plots(directory: Path, reference_directory: Path, references: dict[str, Any],
                  summary: list[dict[str, Any]]) -> str:
    overlays = Figure(figsize=(12, 9), layout="constrained")
    errors = Figure(figsize=(12, 9), layout="constrained")
    overlay_axes, error_axes = overlays.subplots(3, 2).flat, errors.subplots(3, 2).flat
    cases = references["cases"]
    if len(cases) != 5:
        raise ValueError("circuit plot layout requires the five exported benchmark fixtures")
    for index, case in enumerate(cases):
        name = case["name"]
        times, expected, actual = matched_waveforms(
            reference_directory / f"{name}_td.csv", directory / f"ltspice_{name}_td.csv")
        if expected.shape[0] != 1:
            raise ValueError(f"{name} must have exactly one saved voltage probe")
        periodic_times, periodic = waveform(reference_directory / f"{name}_periodic.csv")
        if not np.array_equal(times, periodic_times) or periodic.shape != expected.shape:
            raise ValueError(f"{name} periodic waveform has an incompatible grid/shape")
        overlay, error = overlay_axes[index], error_axes[index]
        overlay.plot(times * 1e3, expected[0], color=JULIA, lw=1.8, label="Julia TD")
        overlay.plot(times * 1e3, actual[0], color=LTSPICE, lw=1.3, ls="--", label="LTspice TD")
        final = times >= times[-1] - 1 / case["parameters"]["f0"] - 1e-15
        overlay.plot(times[final] * 1e3, periodic[0, final], color=KRYLOV, lw=1.1, ls=":",
            label="Julia periodic (last cycle)")
        style_axis(overlay, CASE_LABELS[name], "Time (ms)", "Voltage at a (V)")
        overlay.set_xlim(times[0] * 1e3, times[-1] * 1e3)
        overlay.legend(loc="lower right", fontsize=8)
        difference = (actual[0] - expected[0]) * 1e6
        tolerance = next(row["tolerance_v"] for row in summary
            if row["case"] == name and row["analysis"] == "td") * 1e6
        error.plot(times * 1e3, difference, color=LTSPICE, lw=1.2)
        for sign in (-1, 1):
            error.axhline(sign * tolerance, color=LIMIT, ls="--", lw=1)
        style_axis(error, f"{CASE_LABELS[name]}\nMax difference: {np.max(np.abs(difference)):.3g} microvolt",
            "Time (ms)", "LTspice - Julia TD (microvolt)")
        error.set_xlim(times[0] * 1e3, times[-1] * 1e3)
    overlay_axes[5].set_axis_off()
    overlay_axes[5].text(0.05, 0.6, "Solid blue: Julia transient\nDashed orange: LTspice transient\n"
        "Dotted green: Julia periodic waveform\n(last cycle only; not LTspice HB)",
        transform=overlay_axes[5].transAxes, fontsize=12, linespacing=1.7)
    error_axes[5].set_axis_off()
    error_axes[5].text(0.05, 0.6, "Differences use every saved sample.\nDashed gray: unchanged acceptance limits.\n"
        "Waveform overlaps do not hide error magnitude.", transform=error_axes[5].transAxes,
        fontsize=12, linespacing=1.7)
    return (svg_panel(directory, "circuit_waveforms.svg", overlays,
        "Same-physics RC/RLC and nonlinear circuit transient overlays.")
        + svg_panel(directory, "circuit_errors.svg", errors,
        "Circuit transient differences in microvolts; gray lines show acceptance limits."))


def timing_plots(directory: Path, references: dict[str, Any], summary: list[dict[str, Any]]) -> str:
    rows = [row for row in summary if row["analysis"] == "td" and row["case"] != "transmission_line"]
    line = next(row for row in summary if row["case"] == "transmission_line")
    figure = Figure(figsize=(12, 9), layout="constrained")
    small, ladder = figure.subplots(2, 1)
    positions = np.arange(len(rows))
    keys = ["julia_warm_seconds", "ltspice_median_simulator_seconds", "ltspice_median_wall_seconds"]
    labels = ["Julia warmed solve", "LTspice logged simulation", "LTspice process wall"]
    for offset, key, label, color in zip((-0.24, 0, 0.24), keys, labels, (JULIA, LTSPICE, PROCESS)):
        values = [row[key] * 1e3 for row in rows]
        if not all(math_value > 0 and np.isfinite(math_value) for math_value in values):
            raise ValueError("logarithmic timing plot requires finite, positive transient timings")
        bars = small.barh(positions + offset, values, height=0.22, color=color, label=label)
        small.bar_label(bars, labels=[f"{v:.2f}" for v in values], padding=3, fontsize=8)
    small.set_yticks(positions, [CASE_LABELS[row["case"]] for row in rows])
    small.invert_yaxis()
    small.set_xscale("log")
    small.set_xlim(min(row[key] * 1e3 for row in rows for key in keys) / 2,
        max(row[key] * 1e3 for row in rows for key in keys) * 2)
    small.legend(loc="lower right", fontsize=9)
    style_axis(small, "Circuit transient timings: median of warmed samples", "Time (ms, logarithmic)", "")
    candidates = references["line"]["candidates"]
    values = [c["seconds"] * 1e3 for c in candidates] + [line[key] * 1e3 for key in keys]
    if not all(value > 0 and np.isfinite(value) for value in values):
        raise ValueError("logarithmic line timing plot requires finite, positive timings")
    names = [f"Julia Krylov ({c['states']} states)" for c in candidates] + [
        "Julia full-order banded solve", "LTspice logged simulation", "LTspice process wall"]
    bars = ladder.barh(np.arange(len(values)), values, color=[KRYLOV] * len(candidates) + [JULIA, LTSPICE, PROCESS])
    ladder.bar_label(bars, labels=[f"{v:,.2f} ms" for v in values], padding=5, fontsize=9)
    ladder.set_yticks(np.arange(len(values)), names)
    ladder.invert_yaxis()
    ladder.set_xscale("log")
    ladder.set_xlim(min(values) / 2, max(values) * 2)
    style_axis(ladder, f"{references['line']['sections']}-cell line: full and reduced methods",
        "Time (ms, logarithmic)", "")
    return svg_panel(directory, "timings.svg", figure,
        "Timing scopes differ: Julia excludes compilation/startup; LTspice logged time includes setup/output; "
        "process wall time includes startup/shutdown. Krylov compilation is excluded.")


def report_plots(directory: Path, reference_directory: Path, references: dict[str, Any],
                 summary: list[dict[str, Any]]) -> dict[str, str]:
    with matplotlib.rc_context({"font.family": "DejaVu Sans", "font.size": 10,
        "svg.fonttype": "none", "axes.facecolor": "#f8fafc", "figure.facecolor": "white",
        "path.simplify": False}):
        return {
            "line": line_plots(directory, reference_directory, references, summary),
            "circuits": circuit_plots(directory, reference_directory, references, summary),
            "timings": timing_plots(directory, references, summary),
        }
