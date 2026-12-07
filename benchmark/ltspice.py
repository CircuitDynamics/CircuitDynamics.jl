"""Run installed LTspice against references exported by ltspice_export.jl."""

from __future__ import annotations

import argparse
import csv
import html
import json
import math
import platform
import plistlib
import re
import statistics
import subprocess
import time
import tomllib
from dataclasses import dataclass
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path
from typing import Any

import numpy as np
from spicelib import RawRead

from ltspice_plots import report_plots

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_EXECUTABLE = Path("/Applications/LTspice.app/Contents/MacOS/LTspice")
ANALYSES = ("dc", "ac", "td")
LINE_CONTROLS = {
    "benchmark": {"reltol": 1e-3, "abstol": 1e-12, "vntol": 1e-6, "chgtol": 1e-16, "trtol": 1.0},
    "strict": {"reltol": 1e-6, "abstol": 1e-12, "vntol": 1e-9, "chgtol": 1e-18, "trtol": 1.0},
}


@dataclass
class Job:
    name: str
    analysis: str
    netlist: str
    probes: list[str]
    grid: np.ndarray | None
    reference: np.ndarray
    tolerance: float
    julia_seconds: float
    julia_method: str


def number(value: float) -> str:
    if not math.isfinite(value):
        raise ValueError("netlist quantities must be finite")
    return format(value, ".17g")


def circuit_netlist(case: dict[str, Any], analysis: str) -> str:
    if analysis not in ANALYSES:
        raise ValueError(f"unsupported analysis: {analysis}")
    p = case["parameters"]
    initial = " IC=0" if analysis == "td" else ""
    bias, amplitude, f0 = (number(p[key]) for key in ("bias", "amplitude", "f0"))
    lines = [
        f"Matched Julia fixture: {case['name']} / {analysis}",
        f"V1 s 0 DC {bias} AC {amplitude} SINE({bias} {amplitude} {f0} 0 0 90)",
    ]
    if p["inductance"] > 0:
        lines += [
            f"R1 s b {number(p['resistance'])}",
            f"L1 b a {number(p['inductance'])} Rser=0{initial}",
        ]
    else:
        lines.append(f"R1 s a {number(p['resistance'])}")
    capacitance = number(p["capacitance"])
    if case["name"] in ("native_rc", "native_rlc", "lossy_capacitor"):
        lines.append(f"C1 a 0 {capacitance}{initial}")
        if p["conductance"] > 0:
            lines.append(f"Rleak a 0 {number(1 / p['conductance'])}")
    elif case["name"] == "nonlinear_capacitor":
        lines.append(f"C1 a 0 Q=({capacitance}*x+{number(p['cubic'])}*x**3/3){initial}")
    elif case["name"] == "diode_diffusion":
        current = f"{number(p['saturation_current'])}*(exp(V(a)/{number(p['thermal_voltage'])})-1)"
        charge_current = f"{number(p['saturation_current'])}*(exp(x/{number(p['thermal_voltage'])})-1)"
        lines += [
            f"Bdiode a 0 I=({current})",
            f"C1 a 0 Q=({capacitance}*x+{number(p['transit_time'])}*{charge_current}){initial}",
        ]
    else:
        raise ValueError(f"no same-physics LTspice mapping for {case['name']}")
    if analysis == "dc":
        lines.append(".op")
    elif analysis == "ac":
        frequencies = case["frequency_hz"]
        points_per_decade = (len(frequencies) - 1) / math.log10(frequencies[-1] / frequencies[0])
        if not math.isclose(points_per_decade, round(points_per_decade), abs_tol=1e-10):
            raise ValueError("LTspice AC export requires an integer-points-per-decade grid")
        lines.append(f".ac dec {round(points_per_decade)} {number(frequencies[0])} {number(frequencies[-1])}")
    else:
        lines.append(f".tran 0 {number(case['output_time_s'][-1])} 0 {number(p['maxstep'])} UIC")
    lines += [
        ".save V(a)",
        f".options plotwinsize=0 numdgt=15 method=trap chgtol=1e-18 trtol=0.1 "
        f"gfarad=0 gshunt=0 cshunt=0 reltol={number(p['rtol'])} "
        f"abstol={number(p['atol'])} vntol={number(p['atol'])}",
        ".end",
    ]
    return "\n".join(lines) + "\n"


def line_netlist(base: str, line: dict[str, Any], profile: str = "benchmark") -> str:
    controls = LINE_CONTROLS[profile]
    delay, width, amplitude = (number(line[f"pulse_{key}"]) for key in ("delay", "width", "amplitude"))
    end = number(line["pulse_delay"] + line["pulse_width"])
    source = f"Bdrive source 0 V=if(time<{delay},0,if(time>{end},0,{amplitude}*sin(pi*(time-{delay})/{width})**2))"
    lines = ["Matched Julia full-order LC transmission line"]
    replaced_source = False
    for text in base.splitlines():
        if text.lower().startswith("vdrive "):
            lines.append(source)
            replaced_source = True
        elif text.strip().lower() in (".end",) or text.lower().startswith(".title"):
            continue
        elif re.match(r"^l\d+\s", text, re.IGNORECASE):
            lines.append(text + " Rser=0 IC=0")
        elif re.match(r"^c\d+\s", text, re.IGNORECASE):
            lines.append(text + " IC=0")
        else:
            lines.append(text)
    if not replaced_source:
        raise ValueError("exported ladder is missing Vdrive")
    lines += [
        f".tran 0 {number(line['stop'])} 0 {number(line['maxstep'])} UIC",
        ".save " + " ".join(f"V({probe})" for probe in line["probes"]),
        ".options plotwinsize=0 numdgt=15 method=trap gfarad=0 gshunt=0 cshunt=0 "
        + " ".join(f"{key}={number(value)}" for key, value in controls.items()),
        ".end",
    ]
    return "\n".join(lines) + "\n"


def read_reference(path: Path) -> tuple[np.ndarray, np.ndarray]:
    values = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
    return values[:, 0], values[:, 1:].T


def make_jobs(directory: Path, references: dict[str, Any], line_profile: str = "benchmark") -> list[Job]:
    jobs = []
    for case in references["cases"]:
        for analysis in ANALYSES:
            if analysis == "dc":
                grid, expected, tolerance = None, np.array([[case["dc_voltage"]]]), 1e-9
            elif analysis == "ac":
                grid = np.asarray(case["frequency_hz"], dtype=float)
                expected = np.asarray([np.array(case["ac_real"]) + 1j * np.array(case["ac_imag"])])
                tolerance = 1e-9
            else:
                grid, expected = read_reference(directory / f"{case['name']}_td.csv")
                tolerance = 2e-5
            jobs.append(Job(case["name"], analysis, circuit_netlist(case, analysis), ["a"],
                grid, expected, tolerance, case["julia_warm_seconds"][analysis],
                case["julia_methods"][analysis]))
    line = references["line"]
    grid, expected = read_reference(directory / "line_td.csv")
    tolerance = line["atol"] + line["rtol"] * float(np.max(np.abs(expected)))
    jobs.append(Job("transmission_line", "td",
        line_netlist((directory / "line_base.cir").read_text(), line, line_profile),
        line["probes"], grid, expected, tolerance,
        line["julia_full_seconds"], "full_order_banded_trapezoidal"))
    return jobs


def decode_log(data: bytes) -> str:
    if data.startswith((b"\xff\xfe", b"\xfe\xff")):
        return data.decode("utf-16")
    if b"\x00" in data[:100]:
        encoding = "utf-16-be" if data[:1] == b"\x00" else "utf-16-le"
        return data.decode(encoding)
    return data.decode("utf-8-sig")


def parse_log(data: bytes) -> dict[str, Any]:
    text = decode_log(data)
    failure = re.search(r"(?im)^.*(?:fatal error|\berror:|syntax error|unknown parameter|unknown device|"
        r"timestep too small|singular matrix|simulation failed|error on line|cannot find|"
        r"could not open).*$", text)
    if failure:
        raise RuntimeError(f"LTspice failed: {failure.group(0)}")
    elapsed = re.search(r"Total elapsed time:\s*([\d.eE+-]+)\s*"
                       r"(milliseconds|microseconds|seconds|ms|us|s)\b", text, re.IGNORECASE)
    if elapsed is None:
        raise RuntimeError("LTspice log has no completed-simulation timing marker")
    unit = elapsed.group(2).lower()
    seconds = float(elapsed.group(1)) * (
        1e-3 if unit in ("milliseconds", "ms") else 1e-6 if unit in ("microseconds", "us") else 1)
    if not math.isfinite(seconds) or seconds < 0:
        raise RuntimeError("LTspice reported invalid elapsed time")
    counters = {name: int(value) for name, value in re.findall(
        r"(?m)^(tranpoints|accept|rejected|totiter|matrix size)\s*=\s*(\d+)", text)}
    method = re.search(r"(?m)^method\s*=\s*(.+)", text)
    return {"simulator_seconds": seconds, "counters": counters,
        "integration_method": method.group(1).strip() if method else "not reported"}


def read_output(path: Path, job: Job) -> tuple[np.ndarray | None, np.ndarray]:
    raw = RawRead(path, dialect="ltspice", verbose=False)
    voltage = np.asarray([raw.get_trace(f"V({probe})").get_wave() for probe in job.probes])
    if not np.isfinite(voltage).all():
        raise RuntimeError(f"nonfinite LTspice output: {path}")
    if job.analysis == "dc":
        if voltage.shape != (len(job.probes), 1):
            raise RuntimeError("LTspice DC output must contain exactly one operating point")
        return None, voltage
    axis_name = "time" if job.analysis == "td" else "frequency"
    axis = np.asarray(raw.get_trace(axis_name).get_wave()).real
    if axis.ndim != 1 or len(axis) < 2 or not np.isfinite(axis).all() or np.any(np.diff(axis) <= 0):
        raise RuntimeError(f"invalid LTspice {axis_name} axis")
    return axis, voltage


def resample(axis: np.ndarray, voltage: np.ndarray, grid: np.ndarray) -> np.ndarray:
    if (axis.ndim != 1 or grid.ndim != 1 or not len(axis) or not len(grid)
            or not np.isfinite(axis).all() or not np.isfinite(grid).all()
            or np.any(np.diff(axis) <= 0) or np.any(np.diff(grid) <= 0)
            or voltage.ndim != 2 or voltage.shape[1] != len(axis)
            or not np.isfinite(voltage).all()):
        raise RuntimeError("invalid interpolation grid or waveform")
    epsilon = 1e-12 * max(abs(grid[-1]), np.finfo(float).tiny)
    if axis[0] > grid[0] + epsilon or axis[-1] < grid[-1] - epsilon:
        raise RuntimeError("LTspice output does not cover the reference grid; refusing extrapolation")
    return np.asarray([np.interp(grid, axis, trace) for trace in voltage])


def run_job(executable: Path, job: Job, path: Path, timeout: float, *,
            check_accuracy: bool = True,
            resample_output: bool = True) -> tuple[dict[str, Any], np.ndarray]:
    """Run a batch job with legacy strict checks by default.

    Raw-output mode returns the axis in metrics["output_axis"]; a caller using it
    must perform its own common-grid alignment and accuracy measurement.
    """
    if not resample_output and check_accuracy and job.grid is not None:
        raise ValueError("raw-output policy requires separate common-grid accuracy measurement")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(job.netlist)
    for suffix in (".raw", ".log", ".op.raw", ".stdout", ".stderr"):
        path.with_suffix(suffix).unlink(missing_ok=True)
    command = [str(executable), "-b", str(path)]
    start = time.perf_counter()
    try:
        process = subprocess.run(command, capture_output=True, timeout=timeout, check=False)
    except subprocess.TimeoutExpired as exc:
        path.with_suffix(".stdout").write_bytes(exc.stdout or b"")
        path.with_suffix(".stderr").write_bytes(exc.stderr or b"")
        raise
    wall = time.perf_counter() - start
    path.with_suffix(".stdout").write_bytes(process.stdout if isinstance(process.stdout, bytes) else b"")
    path.with_suffix(".stderr").write_bytes(process.stderr if isinstance(process.stderr, bytes) else b"")
    log_path, raw_path = path.with_suffix(".log"), path.with_suffix(".raw")
    if process.returncode != 0:
        detail = decode_log(log_path.read_bytes()) if log_path.is_file() else repr(process.stderr)
        raise RuntimeError(f"LTspice exited {process.returncode} for {path}:\n{detail}")
    if not log_path.is_file() or not raw_path.is_file():
        raise RuntimeError(f"LTspice did not produce fresh log and waveform files for {path}")
    metrics = parse_log(log_path.read_bytes())
    axis, voltage = read_output(raw_path, job)
    if resample_output and job.grid is not None:
        if axis is None:
            raise RuntimeError("LTspice output is missing the required axis")
        if job.analysis == "ac":
            if len(axis) != len(job.grid) or not np.allclose(axis, job.grid, rtol=1e-12, atol=0):
                raise RuntimeError("LTspice AC grid differs from the exported Julia sweep")
        else:
            voltage = resample(axis, voltage, job.grid)
    if resample_output or check_accuracy:
        if voltage.shape != job.reference.shape:
            raise RuntimeError(f"LTspice/reference output shape mismatch: {voltage.shape} != {job.reference.shape}")
        error = float(np.max(np.abs(voltage - job.reference)))
    else:
        error = math.nan
    if check_accuracy and error > job.tolerance:
        raise RuntimeError(f"{job.name}/{job.analysis}: error {error:.9g} V exceeds {job.tolerance:.9g} V")
    metrics.update(wall_seconds=wall, error_v=error, tolerance_v=job.tolerance,
        raw_points=int(voltage.shape[1] if axis is None else len(axis)),
        raw_bytes=raw_path.stat().st_size, command=command, netlist=str(path))
    if not resample_output:
        metrics["output_axis"] = axis
    return metrics, voltage


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        raise ValueError("refusing to write an empty benchmark table")
    with path.open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def write_report(directory: Path, summary: list[dict[str, Any]], periodic: list[dict[str, Any]],
                 references: dict[str, Any], reference_directory: Path) -> None:
    plots = report_plots(directory, reference_directory, references, summary)
    headers = ["Case", "Analysis", "Julia warm solve (ms)", "LTspice logged (ms)",
        "LTspice process (ms)", "Max voltage difference (V)"]
    table_rows = []
    for row in summary:
        cells = [row["case"], row["analysis"], f"{row['julia_warm_seconds']*1e3:.3f}",
            f"{row['ltspice_median_simulator_seconds']*1e3:.3f}",
            f"{row['ltspice_median_wall_seconds']*1e3:.3f}", f"{row['max_error_v']:.3g}"]
        table_rows.append("<tr>" + "".join(f"<td>{html.escape(cell)}</td>" for cell in cells) + "</tr>")
    line = references["line"]
    settings = ", ".join(f"{key}={value:g}" for key, value in line["ltspice_controls"].items())
    candidates = "".join(f"<li>{html.escape(c['label'])}: {c['states']} states, "
        f"{c['seconds']*1e3:.3f} ms warmed integration; {c['compile_seconds']:.3f} s compilation.</li>"
        for c in line["candidates"])
    checks = "".join(f"<li>{html.escape(c['case'])}: settled LTspice transient versus Julia periodic "
        f"waveform, max difference {c['error_v']:.3g} V (limit {c['tolerance_v']:.3g} V).</li>"
        for c in periodic)
    julia_environment = references.get("julia_environment", {})
    blas_threads = references.get("blas_threads", references.get("julia_blas_threads", "not reported"))
    if isinstance(julia_environment, dict):
        blas_threads = julia_environment.get("blas_threads", blas_threads)
    document = f"""<!doctype html><html lang="en"><meta charset="utf-8">
<title>Matched LTspice / Julia benchmarks</title>
<style>body{{font:16px system-ui;max-width:1200px;margin:32px auto;padding:0 20px;color:#172033}}
table{{border-collapse:collapse;width:100%}}td,th{{border:1px solid #ccd3dc;padding:8px;text-align:right}}
td:first-child,th:first-child{{text-align:left}}th{{background:#eef2f8}}code{{background:#eef2f8}}
figure{{margin:24px 0}}figure svg{{width:100%;height:auto;display:block}}
figcaption{{color:#475569;font-size:14px;margin:8px 0 24px}}
nav{{display:flex;flex-wrap:wrap;gap:18px;padding:12px 0}}
.table-scroll{{overflow-x:auto}}</style>
<h1>LTspice versus Julia: matched circuit benchmarks</h1>
<p>LTspice {html.escape(references['ltspice_version'])}; {summary[0]['repetitions']} warmed samples per
job after first observation and one warm-up. Julia BLAS thread count from export metadata:
{html.escape(str(blas_threads))}; Python applies no BLAS-thread override. LTspice uses its installed threading default.
All reported runs passed the voltage checks.</p>
<nav><a href="#line-plots">Line waveforms</a><a href="#timings">Timing charts</a>
<a href="#circuit-plots">Circuit waveforms and errors</a><a href="#numbers">Numerical results</a></nav>
<h2 id="line-plots">{line['sections']}-cell line: waveform agreement and errors</h2>
<p>All saved times at input, midpoint and load. The selected Julia Krylov model is shown alongside
both full-order solvers. Error panels make the small waveform differences visible.</p>
{plots['line']}
<h2 id="timings">Measured transient timings</h2>
{plots['timings']}
<h2 id="circuit-plots">Circuit waveforms and errors</h2>
<p>Overlays show six transient periods; Julia's independently solved periodic waveform is shown
only in the final cycle. Difference panels retain every saved sample, without downsampling.</p>
{plots['circuits']}
<h2 id="numbers">Numerical results: DC, AC and transient</h2>
<div class="table-scroll"><table><tr>{''.join(f'<th>{h}</th>' for h in headers)}</tr>{''.join(table_rows)}</table></div>
<h2>Timing scope matters</h2>
<p>Julia timings exclude package startup, compilation, validation and disk export. LTspice's
logged elapsed time includes its simulation setup/solve/output work and is rounded to milliseconds;
zero means below its reporting resolution, not free computation. Process wall time additionally
includes application startup and shutdown. RAW parsing, interpolation and validation are untimed.
These columns are not identical-scope microbenchmarks; compare end-to-end and simulator times separately.</p>
<p>Same component values, DC bias, cosine source, zero initial stored energy, stop time and maximum
step limits. Inductor series resistance and optional shunt parasitics are explicitly zero.
LTspice reports adaptive modified-trapezoidal integration, including waveform post-processing;
Julia uses its existing stepping strategy. No claim of equal step count or equal residual controls:
LTspice circuit reltol/abstol/vntol and Julia scaled Newton residual tolerances have different meanings.
Circuit jobs additionally use chgtol=1e-18 C and trtol=0.1; these were tightened after the default
LTspice charge/truncation controls failed the unchanged 20-microvolt RC waveform threshold.
Both retain the full physical circuits, and only requested probe voltages are saved.</p>
<h2>{line['sections']}-cell transmission line</h2>
<p>{line['states']} full LC states; same raised-cosine pulse and three probes.
LTspice profile <strong>{html.escape(line['ltspice_profile'])}</strong>: {html.escape(settings)};
maxstep={line['maxstep']:.9g} s.
Acceptance: {line['atol']:.3g} V + {line['rtol']:.3g} times the Julia full-response peak.
The reduced Julia candidates use the same finite ladder:</p><ul>{candidates}</ul>
<h2>Periodic cross-check (not an LTspice HB benchmark)</h2><ul>{checks}</ul>
<p>LTspice does not provide the Julia periodic MNA harmonic-balance method.
Checks use the last period of an independently integrated six-period transient;
no FFT or transient timing is relabeled as HB.</p>
<p>The diode fixture uses an exponential behavioral current plus a charge-defined capacitor,
not a vendor diode model: I=Is*(exp(v/VT)-1), Q=C*v+tau*I(v).
The nonlinear capacitor uses Q=C*v+alpha*v^3/3. This preserves the Julia laws without adding
vendor junction physics or temperature-dependent parameters.</p>
<p>Files: <a href="summary.csv">summary.csv</a>, <a href="samples.csv">samples.csv</a>,
<a href="validation.csv">validation.csv</a>, <a href="results.json">results.json</a>.
Generated netlists, logs and RAW files are retained under <code>runs/</code>.</p></html>"""
    (directory / "report.html").write_text(document)


def regenerate_report(directory: Path, line_profile: str = "benchmark") -> None:
    with (directory / "references.toml").open("rb") as file:
        references = tomllib.load(file)
    profile_directory = directory / line_profile
    results = json.loads((profile_directory / "results.json").read_text())
    references["line"] = results["line"]
    references["ltspice_version"] = results["environment"]["ltspice_version"]
    write_report(profile_directory, results["summary"], results["periodic_checks"], references, directory)
    print("Regenerated report from saved results (no simulations):", profile_directory / "report.html")


def benchmark(directory: Path, executable: Path, repetitions: int, timeout: float,
              line_profile: str = "benchmark") -> None:
    if repetitions < 1 or not math.isfinite(timeout) or timeout <= 0:
        raise ValueError("repetitions and timeout must be positive")
    if not executable.is_file():
        raise FileNotFoundError(f"LTspice executable not found: {executable}")
    with (directory / "references.toml").open("rb") as file:
        references = tomllib.load(file)
    jobs = make_jobs(directory, references, line_profile)
    reference_directory = directory
    directory = directory / line_profile
    directory.mkdir(parents=True, exist_ok=True)
    references["line"]["ltspice_controls"] = LINE_CONTROLS[line_profile]
    references["line"]["ltspice_profile"] = line_profile
    plist = executable.parent.parent / "Info.plist"
    with plist.open("rb") as file:
        ltspice_version = plistlib.load(file)["CFBundleShortVersionString"]
    summary, samples, periodic_checks = [], [], []
    references["ltspice_version"] = ltspice_version
    for filename in ("report.html", "summary.csv", "samples.csv", "validation.csv", "results.json"):
        (directory / filename).unlink(missing_ok=True)
    for job in jobs:
        records = []
        kinds = [("first_observed", 0), ("warmup", 0)] + [("warmed", k) for k in range(1, repetitions + 1)]
        for kind, index in kinds:
            path = directory / "runs" / f"{job.name}_{job.analysis}" / f"{kind}_{index}.cir"
            metrics, voltage = run_job(executable, job, path, timeout)
            sample = {"case": job.name, "analysis": job.analysis, "kind": kind, "index": index, **metrics}
            samples.append(sample)
            records.append(sample)
        warmed = [row for row in records if row["kind"] == "warmed"]
        row = {"case": job.name, "analysis": job.analysis, "julia_method": job.julia_method,
            "ltspice_integration_method": warmed[-1]["integration_method"],
            "julia_warm_seconds": job.julia_seconds,
            "ltspice_first_wall_seconds": records[0]["wall_seconds"],
            "ltspice_median_simulator_seconds": statistics.median(s["simulator_seconds"] for s in warmed),
            "ltspice_median_wall_seconds": statistics.median(s["wall_seconds"] for s in warmed),
            "max_error_v": max(s["error_v"] for s in records), "tolerance_v": job.tolerance,
            "raw_points": warmed[-1]["raw_points"], "repetitions": repetitions}
        summary.append(row)
        print(f"{job.name:24s} {job.analysis:3s} Julia {job.julia_seconds*1e3:9.3f} ms; "
            f"LTspice log {row['ltspice_median_simulator_seconds']*1e3:9.3f} ms; "
            f"process {row['ltspice_median_wall_seconds']*1e3:9.3f} ms; error {row['max_error_v']:.3g} V", flush=True)
        if job.analysis == "td" and job.name != "transmission_line":
            case = next(c for c in references["cases"] if c["name"] == job.name)
            grid, expected = read_reference(reference_directory / f"{job.name}_periodic.csv")
            final = grid >= grid[-1] - 1 / case["parameters"]["f0"] - 1e-15
            error = float(np.max(np.abs(voltage[:, final] - expected[:, final])))
            if error > 2e-5:
                raise RuntimeError(f"{job.name}: settled LTspice transient/Julia periodic error {error} V exceeds 2e-5 V")
            periodic_checks.append({"case": job.name, "check": "settled_td_vs_julia_periodic",
                "error_v": error, "tolerance_v": 2e-5})
        if job.analysis == "td":
            if job.grid is None:
                raise RuntimeError("transient job is missing its reference grid")
            np.savetxt(directory / f"ltspice_{job.name}_td.csv", np.column_stack((job.grid, voltage.T)),
                delimiter=",", header="time_s," + ",".join(job.probes), comments="")
    environment = {"created_utc": datetime.now(timezone.utc).isoformat(), "ltspice_version": ltspice_version,
        "executable": str(executable), "python_version": platform.python_version(),
        "platform": platform.platform(), "numpy_version": version("numpy"),
        "spicelib_version": version("spicelib"), "repetitions": repetitions, "timeout_seconds": timeout,
        "ltspice_thread_setting": "installed default; macOS 17.0.42 rejects .options numthreads",
        "julia_environment": references["julia_environment"]}
    (directory / "results.json").write_text(json.dumps(
        {"environment": environment, "summary": summary, "samples": samples,
         "periodic_checks": periodic_checks, "line": references["line"]}, indent=2) + "\n")
    write_csv(directory / "summary.csv", summary)
    write_csv(directory / "samples.csv", [{k: v for k, v in s.items() if k not in ("command", "counters")}
        for s in samples])
    write_csv(directory / "validation.csv", [{"case": s["case"], "check": s["analysis"] + "_vs_julia",
        "error_v": s["max_error_v"], "tolerance_v": s["tolerance_v"]} for s in summary] + periodic_checks)
    write_report(directory, summary, periodic_checks, references, reference_directory)
    print("Validated report:", directory / "report.html")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "benchmark" / "results" / "ltspice")
    parser.add_argument("--executable", type=Path, default=DEFAULT_EXECUTABLE)
    parser.add_argument("--repetitions", type=int, default=3)
    parser.add_argument("--timeout", type=float, default=120)
    parser.add_argument("--line-profile", choices=list(LINE_CONTROLS), default="benchmark",
        help="benchmark: same waveform threshold with looser controls; strict: much tighter local controls")
    parser.add_argument("--report-only", action="store_true",
        help="regenerate plots and HTML from saved results without launching LTspice or Julia")
    args = parser.parse_args()
    if args.report_only:
        regenerate_report(args.output.resolve(), args.line_profile)
    else:
        benchmark(args.output.resolve(), args.executable.resolve(), args.repetitions, args.timeout, args.line_profile)


if __name__ == "__main__":
    main()
