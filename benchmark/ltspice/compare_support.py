"""Validated wire format, same-physics netlists and accuracy measurements."""

from __future__ import annotations

import csv
import json
import math
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np


class UnsupportedCase(ValueError):
    """The registry cannot be represented without changing its physics."""


class InvalidOutput(RuntimeError):
    """A completed process did not provide a valid waveform or result."""


def finite_positive(value: Any, name: str) -> float:
    if isinstance(value, bool):
        raise ValueError(f"{name} must be finite and positive, not boolean")
    try:
        result = float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{name} must be finite and positive") from exc
    if not math.isfinite(result) or result <= 0:
        raise ValueError(f"{name} must be finite and positive")
    return result


def safe_name(name: str) -> str:
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name) or ".." in name:
        raise ValueError(f"unsafe case/artifact name: {name!r}")
    return name


def toml_value(value: Any) -> str:
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, str):
        return json.dumps(value, ensure_ascii=True)
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        if not math.isfinite(value):
            raise ValueError("TOML numbers must be finite")
        return repr(value)
    if isinstance(value, (list, tuple)):
        return "[" + ", ".join(toml_value(item) for item in value) + "]"
    raise ValueError(f"unsupported TOML value: {type(value).__name__}")


def request_text(values: dict[str, Any]) -> str:
    for key in values:
        if not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", key):
            raise ValueError(f"invalid TOML key: {key!r}")
    return "".join(f"{key} = {toml_value(value)}\n" for key, value in values.items())


def write_request(path: Path, values: dict[str, Any]) -> None:
    text = request_text(values)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def write_batch_request(path: Path, requests: list[dict[str, Any]], output: Path) -> None:
    if not requests or not all(isinstance(item, dict) and isinstance(item.get("output"), str)
                               for item in requests):
        raise ValueError("batch requests require nonempty tables with output directories")
    directories = [Path(item["output"]).resolve() for item in requests]
    if len(set(directories)) != len(directories):
        raise ValueError("batch requests require distinct output directories")
    text = request_text({"output": str(output)})
    text += "".join("\n[[requests]]\n" + request_text(item) for item in requests)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


@dataclass
class Waveform:
    grid: np.ndarray
    values: np.ndarray

    def validate(self) -> None:
        if (self.grid.ndim != 1 or not len(self.grid)
                or self.values.ndim != 2 or self.values.shape[1] != len(self.grid)
                or not self.values.shape[0] or not np.isfinite(self.grid).all()
                or not np.isfinite(self.values).all() or np.any(np.diff(self.grid) <= 0)):
            raise InvalidOutput("nonfinite, unordered or inconsistent waveform")

    def on_grid(self, grid: np.ndarray) -> np.ndarray:
        self.validate()
        grid = np.asarray(grid, dtype=float)
        if (grid.ndim != 1 or not len(grid) or not np.isfinite(grid).all()
                or np.any(np.diff(grid) <= 0)):
            raise InvalidOutput("invalid common comparison grid")
        if grid[0] < self.grid[0] or grid[-1] > self.grid[-1]:
            raise InvalidOutput("waveform does not cover common grid; refusing extrapolation")
        if len(self.grid) == 1:
            if not np.array_equal(grid, self.grid):
                raise InvalidOutput("single-point operating point grid must agree")
            return self.values.copy()
        return np.asarray([np.interp(grid, self.grid, trace) for trace in self.values])


def read_waveform(path: Path, probes: list[str], analysis: str) -> Waveform:
    with path.open(encoding="utf-8-sig", newline="") as file:
        reader = csv.DictReader(file, strict=True)
        try:
            headers = reader.fieldnames
            records = list(reader)
        except (csv.Error, UnicodeError) as exc:
            raise InvalidOutput(f"invalid waveform CSV encoding/structure: {exc}") from exc
        if not headers or len(set(headers)) != len(headers):
            raise InvalidOutput("missing or duplicate waveform CSV columns")
        columns = ([f"{p}_{part}" for p in probes for part in ("real", "imag")]
                   if analysis == "ac" else probes)
        if not all(column in headers[1:] for column in columns):
            raise InvalidOutput(f"waveform CSV missing probe columns {columns!r}")
        try:
            grid = np.asarray([float(row[headers[0]]) for row in records], dtype=float)
            if analysis == "ac":
                values = np.asarray([[complex(float(row[f"{p}_real"]), float(row[f"{p}_imag"]))
                                      for row in records] for p in probes])
            else:
                values = np.asarray([[float(row[p]) for row in records] for p in probes])
        except (TypeError, ValueError, KeyError) as exc:
            raise InvalidOutput(f"invalid numeric waveform CSV: {exc}") from exc
    result = Waveform(grid, values)
    result.validate()
    if analysis == "dc" and not np.array_equal(grid, [0.0]):
        raise InvalidOutput("DC waveform must contain exactly one point at zero")
    if analysis == "ac" and grid[0] <= 0:
        raise InvalidOutput("AC waveform frequencies must be positive")
    if analysis == "td" and grid[0] < 0:
        raise InvalidOutput("transient waveform time must be nonnegative")
    return result


def error_metrics(actual: np.ndarray, reference: np.ndarray,
                  atol: float, reltol: float) -> dict[str, float]:
    atol = finite_positive(atol, "error absolute scale")
    reltol = finite_positive(reltol, "error relative scale")
    actual, reference = np.asarray(actual), np.asarray(reference)
    if (actual.shape != reference.shape or actual.ndim != 2 or not actual.size
            or not np.isfinite(actual).all() or not np.isfinite(reference).all()):
        raise InvalidOutput("accuracy measurement requires finite, same-shaped probe values")
    difference = np.abs(actual - reference)
    peak = np.max(np.abs(reference), axis=1, keepdims=True)
    denominator = atol + reltol * np.abs(reference)
    nonzero = peak > 0
    relative = np.divide(difference, peak, out=np.zeros_like(difference), where=nonzero)
    # Relative error is undefined for a zero reference; the absolute/normalized errors remain useful.
    relative_error = float(np.max(relative)) if np.all(nonzero) else math.nan
    return {
        "absolute_error": float(np.max(difference)),
        "relative_error": relative_error,
        "normalized_error": float(np.max(difference / denominator)),
        "real_absolute_error": float(np.max(np.abs(actual.real - reference.real))),
        "imag_absolute_error": float(np.max(np.abs(actual.imag - reference.imag))),
    }


def matched_candidate(candidates: list[dict[str, Any]], target: float, lower: float,
                      upper: float, reference_verified: bool) -> tuple[dict[str, Any] | None, str]:
    if not reference_verified:
        return None, "unverified_reference"
    if not math.isfinite(target) or target <= 0:
        return None, "no_match"
    good = [c for c in candidates if c.get("status") == "completed"
            and math.isfinite(c["normalized_error"]) and c["normalized_error"] > 0]
    matches = [c for c in good if lower <= c["normalized_error"] / target <= upper]
    if matches:
        return min(matches, key=lambda c: abs(math.log(c["normalized_error"] / target))), "matched"
    return None, "no_match"


def analysis_grid(case: dict[str, Any], analysis: str) -> np.ndarray:
    key = "frequency_hz" if analysis == "ac" else "time_s"
    grid = np.asarray([0.0] if analysis == "dc" else case.get(key, []), dtype=float)
    if (grid.ndim != 1 or not len(grid) or not np.isfinite(grid).all()
            or np.any(np.diff(grid) <= 0)):
        raise UnsupportedCase(f"invalid/missing {key} comparison grid")
    if analysis == "ac" and (len(grid) < 2 or grid[0] <= 0):
        raise UnsupportedCase("AC requires a positive multi-point frequency sweep")
    if analysis == "td" and (len(grid) < 2 or grid[0] != 0):
        raise UnsupportedCase("transient common grid must start at zero")
    return grid


def physical_netlist(case: dict[str, Any], analysis: str, profile: str,
                     catalog_directory: Path) -> str:
    if analysis not in ("dc", "ac", "td"):
        raise UnsupportedCase(f"unsupported LTspice analysis: {analysis}")
    source = case.get("cir", "")
    if "\n" not in source:
        source_path = catalog_directory / source
        if not source or not source_path.is_file():
            raise UnsupportedCase(f"missing physical .cir for {case['name']}")
        source = source_path.read_text(encoding="utf-8")
    lines = source.splitlines()
    if any(re.match(r"^\s*\.(?:end|op|ac|tran|dc|options|save)\b", line, re.I) for line in lines):
        raise UnsupportedCase("physical base must not contain analysis/options/.end directives")
    probes = case.get("probes", [])
    if not probes or not all(re.fullmatch(r"[A-Za-z0-9_.$:+-]+", p) for p in probes):
        raise UnsupportedCase("invalid or missing voltage probes")
    grid = analysis_grid(case, analysis)
    controls = case.get("controls", {})
    # No artificial shunt/series parasitics; retain the registry's source and physical elements.
    initial = case.get("initial_conditions", case.get("initial", {}))
    if not isinstance(initial, dict):
        raise UnsupportedCase("initial_conditions must map physical element names to their IC values")
    zero_storage = initial.get("convention") == "zero_storage"
    if "convention" in initial and not zero_storage:
        raise UnsupportedCase(f"unsupported initial-state convention: {initial['convention']}")
    for index, line in enumerate(lines):
        if re.match(r"^\s*l\S+\s+\S+\s+\S+\s+", line, re.I) and not re.search(r"\bRser\s*=", line, re.I):
            lines[index] += " Rser=0"
        if (zero_storage and analysis == "td"
                and re.match(r"^\s*[cl]\S+\s+\S+\s+\S+\s+", line, re.I)):
            existing = re.search(r"\bIC\s*=\s*([^\s]+)", line, re.I)
            if existing and float(existing.group(1)) != 0:
                raise UnsupportedCase("physical base IC contradicts zero_storage convention")
            if not existing:
                lines[index] += " IC=0"
    if isinstance(initial, dict) and analysis == "td":
        for index, line in enumerate(lines):
            name = line.split(maxsplit=1)[0] if line.split() else ""
            if name in initial and not re.search(r"\bIC\s*=", line, re.I):
                try:
                    value = float(initial[name])
                except (TypeError, ValueError, OverflowError) as exc:
                    raise UnsupportedCase(f"invalid initial condition for {name}") from exc
                lines[index] += f" IC={toml_value(value)}"
    if analysis != "td":
        lines = [re.sub(r"\s+IC\s*=\s*[^\s]+", "", line, flags=re.I) for line in lines]
    if analysis == "dc":
        directive = ".op"
    elif analysis == "ac":
        linear = np.linspace(grid[0], grid[-1], len(grid))
        if np.allclose(grid, linear, rtol=1e-10, atol=0):
            directive = f".ac lin {len(grid)} {grid[0]:.17g} {grid[-1]:.17g}"
        else:
            count = (len(grid) - 1) / math.log10(grid[-1] / grid[0])
            if (not math.isfinite(count) or count < 1
                    or not math.isclose(count, round(count), abs_tol=1e-8)
                    or not np.allclose(grid, np.geomspace(grid[0], grid[-1], len(grid)),
                                       rtol=1e-10, atol=0)):
                raise UnsupportedCase("AC grid is neither linear nor integer-points-per-decade")
            directive = f".ac dec {round(count)} {grid[0]:.17g} {grid[-1]:.17g}"
    else:
        step = finite_positive(controls.get("maxstep", np.min(np.diff(grid))), "maxstep")
        directive = f".tran 0 {grid[-1]:.17g} 0 {step:.17g}"
        if case.get("uic", initial.get("uic", False)):
            directive += " UIC"
    options = {"plotwinsize": 0, "numdgt": 15, "gfarad": 0, "gshunt": 0, "cshunt": 0}
    if profile == "tight":
        options.update(reltol=1e-7, abstol=1e-13, vntol=1e-10, chgtol=1e-19, trtol=0.1)
    elif profile != "default":
        raise ValueError(f"unknown LTspice profile: {profile}")
    for key, value in controls.items():
        if key in ("maxstep", "reltol", "atol"):
            finite_positive(value, key)
    return "\n".join([f"Registry physical case: {case['name']} / {analysis}", *lines, directive,
                      ".save " + " ".join(f"V({p})" for p in probes),
                      ".options " + " ".join(f"{key}={value:.17g}" for key, value in options.items()),
                      ".end", ""])
