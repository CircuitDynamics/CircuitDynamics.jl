"""One-command, registry-driven LTspice/Julia accuracy and timing comparison.

Run from any directory: python benchmark/ltspice/compare.py --julia /path/to/julia
"""

from __future__ import annotations

import argparse
import csv
import html
import json
import math
import os
import platform
import plistlib
import shlex
import statistics
import subprocess
import sys
import time
import tomllib
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "benchmark"))
from ltspice import DEFAULT_EXECUTABLE, Job, run_job  # noqa: E402
from compare_support import (  # noqa: E402
    InvalidOutput, UnsupportedCase, Waveform, analysis_grid, error_metrics,
    finite_positive, matched_candidate, physical_netlist, read_waveform,
    safe_name, write_batch_request, write_request,
)

FIELDS = (
    "case", "analysis", "lt_profile", "status", "detail", "reference_kind",
    "reference_verified", "reference_uncertainty_absolute", "reference_uncertainty_normalized",
    "reference_refinement_pairs", "reference_controls", "reference_refinement_control", "reference_precision_goal_absolute",
    "error_atol", "error_reltol", "match_band_lower", "match_band_upper",
    "lt_absolute_error", "lt_relative_error", "lt_real_absolute_error", "lt_imag_absolute_error",
    "lt_normalized_error", "declared_absolute_tolerance", "lt_accuracy_status",
    "julia_accuracy_status", "lt_first_logged_seconds", "lt_first_wall_seconds",
    "lt_warm_logged_seconds", "lt_warm_wall_seconds", "lt_method", "lt_controls",
    "julia_absolute_error", "julia_relative_error", "julia_normalized_error",
    "julia_cold_wall_seconds", "julia_build_seconds", "julia_first_solve_seconds", "julia_warm_seconds",
    "julia_process_wall_seconds", "julia_cold_scope", "julia_cold_first_solve_seconds",
    "julia_cold_absolute_error", "julia_cold_normalized_error", "julia_cold_artifact_directory",
    "julia_method", "julia_grid_kind", "julia_blas_threads", "julia_process_scope", "julia_batch_id", "julia_first_scope",
    "julia_controls_field", "julia_unused_controls", "julia_tolerance_semantics", "julia_effectivecontrols",
    "candidate_controls", "error_ratio",
    "lt_logged_over_julia_warm", "lt_wall_over_julia_cold", "sweep_bracketed",
    "candidate_strategy", "direct_solver_accuracy_status", "candidate_statuses", "ltspice_available",
    "repetitions", "artifact_directory",
)


class RunFailure(RuntimeError):
    def __init__(self, status: str, detail: str, *, wall_seconds: float | None = None):
        super().__init__(detail)
        self.status = status
        self.wall_seconds = wall_seconds


def julia_command(julia: Path, *arguments: str) -> list[str]:
    return [str(julia), "--startup-file=no", f"--project={ROOT}",
            str(ROOT / "benchmark/ltspice/run.jl"), *arguments]


def command_run(command: list[str], directory: Path, timeout: float) -> float:
    directory.mkdir(parents=True, exist_ok=True)
    for filename in ("stdout.log", "stderr.log"):
        (directory / filename).unlink(missing_ok=True)
    (directory / "command.json").write_text(json.dumps(command, indent=2) + "\n", encoding="utf-8")
    start = time.perf_counter()
    try:
        process = subprocess.run(command, capture_output=True, timeout=timeout, check=False, cwd=ROOT)
    except subprocess.TimeoutExpired as exc:
        (directory / "stdout.log").write_bytes(exc.stdout or b"")
        (directory / "stderr.log").write_bytes(exc.stderr or b"")
        raise RunFailure("timeout", f"not completed within {timeout:g} s: {command!r}",
                         wall_seconds=time.perf_counter() - start) from exc
    except OSError as exc:
        raise RunFailure("process_failed", f"cannot launch {command[0]}: {exc}",
                         wall_seconds=time.perf_counter() - start) from exc
    elapsed = time.perf_counter() - start
    (directory / "stdout.log").write_bytes(process.stdout)
    (directory / "stderr.log").write_bytes(process.stderr)
    if process.returncode:
        detail = (process.stderr + b"\n" + process.stdout).decode("utf-8", errors="replace")
        raise RunFailure("solver_failed", f"exit {process.returncode}: {detail}", wall_seconds=elapsed)
    return elapsed


def load_catalog(julia: Path, directory: Path, timeout: float) -> tuple[list[dict[str, Any]], Path]:
    # Remove only files whose stale contents could masquerade as this command's output.
    output = directory / "catalog"
    output.mkdir(parents=True, exist_ok=True)
    old_catalog = output / "catalog.toml"
    if old_catalog.is_file():
        try:
            with old_catalog.open("rb") as file:
                previous = tomllib.load(file)
            for case in previous.get("cases", []):
                names = [case.get("cir", ""), *case.get("analytic_waveforms", {}).values()]
                for spec in case.get("independent_waveforms", {}).values():
                    if isinstance(spec, dict):
                        names.extend([spec.get("waveform", ""), spec.get("finer_waveform", "")])
                for name in names:
                    if isinstance(name, str) and name and "\n" not in name:
                        artifact = output / name
                        if artifact.resolve().is_relative_to(output.resolve()) and artifact.suffix in (".cir", ".csv"):
                            artifact.unlink(missing_ok=True)
        except (OSError, ValueError, TypeError, AttributeError):
            # A corrupt old catalog is not evidence; only the newly generated catalog is loaded below.
            pass
    (output / "catalog.toml").unlink(missing_ok=True)
    started_ns = time.time_ns()
    command_run(julia_command(julia, "catalog", str(output)), output, timeout)
    path = output / "catalog.toml"
    if not path.is_file():
        raise InvalidOutput("Julia catalog command did not produce fresh catalog.toml")
    with path.open("rb") as file:
        catalog = tomllib.load(file)
    if catalog.get("protocol_version", 1) != 1:
        raise InvalidOutput(f"unsupported Julia catalog protocol_version: {catalog['protocol_version']}")
    cases = catalog.get("cases", [])
    if not isinstance(cases, list) or not cases or not all(isinstance(case, dict) for case in cases):
        raise InvalidOutput("Julia catalog requires a nonempty array of case tables")
    for case in cases:
        if not isinstance(case.get("name"), str):
            raise InvalidOutput("Julia catalog case name must be a string")
        for key in ("probes", "analyses"):
            if not isinstance(case.get(key), list) or not all(isinstance(p, str) for p in case[key]):
                raise InvalidOutput(f"Julia catalog {key} must be an array of strings")
        for key in ("controls", "tolerances", "analytic_waveforms", "independent_waveforms", "candidate_strategy"):
            if not isinstance(case.get(key, {}), dict):
                raise InvalidOutput(f"Julia catalog {key} must be a table")
        if not isinstance(case.get("cir", ""), str):
            raise InvalidOutput("Julia catalog cir must be a file path or physical netlist string")
        estimate = case.get("estimated_unknowns", 0)
        if (not isinstance(estimate, (int, float)) or isinstance(estimate, bool)
                or not math.isfinite(estimate) or estimate < 0):
            raise InvalidOutput("Julia catalog estimated_unknowns must be finite and nonnegative")
        case["_catalog_started_ns"] = started_ns
    names = [safe_name(case["name"]) for case in cases]
    if len(set(names)) != len(names):
        raise InvalidOutput("Julia catalog contains duplicate case names")
    return cases, output


def prepare_request(case: dict[str, Any], analysis: str, directory: Path,
                    repetitions: int, controls: dict[str, float], profile: str) -> dict[str, Any]:
    directory.mkdir(parents=True, exist_ok=True)
    for filename in ("result.toml", "waveform.csv", "reference.csv", "command.json", "stdout.log", "stderr.log"):
        (directory / filename).unlink(missing_ok=True)
    request = {"case": case["name"], "analysis": analysis, "output": str(directory),
               "repetitions": repetitions, "profile": profile, **controls}
    allow_large = case.get("allow_large", False)
    if not isinstance(allow_large, bool):
        raise ValueError("allow_large must be an explicit boolean")
    request["allow_large"] = allow_large
    for key, value in controls.items():
        finite_positive(value, key)
    return request


def solve(julia: Path, case: dict[str, Any], analysis: str, directory: Path,
          repetitions: int, timeout: float, controls: dict[str, float], profile: str) -> dict[str, Any]:
    request = prepare_request(case, analysis, directory, repetitions, controls, profile)
    request_path = directory / "request.toml"
    write_request(request_path, request)
    wall = command_run(julia_command(julia, "solve", str(request_path)), directory, timeout)
    return read_solve_result(case, analysis, directory, repetitions, controls, profile, wall)


def cold_solve(julia: Path, case: dict[str, Any], analysis: str, directory: Path,
               timeout: float, controls: dict[str, float]) -> dict[str, Any]:
    request = prepare_request(case, analysis, directory, 1, controls, "candidate")
    request["measurement_mode"] = "cold"
    request_path = directory / "request.toml"
    write_request(request_path, request)
    wall = command_run(julia_command(julia, "solve", str(request_path)), directory, timeout)
    return read_solve_result(case, analysis, directory, 1, controls, "candidate", wall, cold_only=True)


def read_solve_result(case: dict[str, Any], analysis: str, directory: Path,
                      repetitions: int, controls: dict[str, float], profile: str,
                      wall: float | None, *, batch_index: int | None = None,
                      batch_size: int | None = None, batch_id: str | None = None,
                      cold_only: bool = False) -> dict[str, Any]:
    result_path = directory / "result.toml"
    if not result_path.is_file():
        raise InvalidOutput("Julia solve did not produce fresh result.toml")
    with result_path.open("rb") as file:
        result = tomllib.load(file)
    status = result.get("status", "completed")
    if status not in ("completed", "success", "ok"):
        raise RunFailure(str(status), str(result.get("detail", result.get("error", result.get("reason", status)))))
    for key, expected in (("case", case["name"]), ("analysis", analysis),
                          ("profile", profile), ("repetitions", repetitions)):
        if key in result and result[key] != expected:
            raise InvalidOutput(f"Julia result {key} does not match the request")
    shared = batch_size is not None or result.get("shared_process") is True
    if cold_only and (shared or result.get("measurement_mode") != "cold"
                      or type(result.get("observations")) is not int or result["observations"] != 1
                      or "warm_seconds" in result or "samples_seconds" in result):
        raise InvalidOutput("cold result must confirm exactly one analysis, without warm samples or shared JIT")
    if batch_size is not None:
        if (result.get("batch_index") != batch_index or result.get("batch_size") != batch_size
                or result.get("shared_process") is not True
                or result.get("per_request_cold_available") is not False):
            raise InvalidOutput("Julia batch result must confirm index/size and shared-process timing scope")
    if shared or result.get("per_request_cold_available") is False:
        wall = None
    if cold_only and (wall is None or not math.isfinite(wall) or wall <= 0):
        raise InvalidOutput("standalone cold observation requires a positive external process timer")
    waveform_name = result.get("waveform", "waveform.csv")
    if waveform_name != "waveform.csv":
        raise InvalidOutput("Julia waveform must use the agreed waveform.csv artifact")
    if not (directory / waveform_name).is_file():
        raise InvalidOutput("Julia solve did not produce a fresh waveform.csv")
    waveform = read_waveform(directory / waveform_name, case["probes"], analysis)
    timing_keys = ("first_seconds", *(("warm_seconds",) if not cold_only else ()),
                   *(("build_seconds",) if "build_seconds" in result else ()))
    for key in timing_keys:
        value = result.get(key)
        if (not isinstance(value, (int, float)) or isinstance(value, bool)
                or not math.isfinite(value) or value < 0):
            raise InvalidOutput(f"invalid/missing Julia {key}")
    raw_samples = result.get("samples_seconds", [])
    if (not isinstance(raw_samples, list) or not all(isinstance(s, (int, float))
                                                    and not isinstance(s, bool) for s in raw_samples)):
        raise InvalidOutput("Julia samples_seconds must be an array of numeric timings")
    samples = [float(s) for s in raw_samples]
    if not cold_only and (len(samples) != repetitions or not all(math.isfinite(s) and s >= 0 for s in samples)
            or not math.isclose(float(result["warm_seconds"]), statistics.median(samples), rel_tol=1e-9,
                                abs_tol=1e-15)):
        raise InvalidOutput("Julia warm timing must be the median of requested finite internal samples")
    controls_field = next((name for name in ("effectivecontrols", "effective_controls", "controls")
                           if name in result), None)
    if controls_field is None:
        raise InvalidOutput("Julia controls table is missing; does not confirm requested controls")
    effective = result.get(controls_field, {})
    if not isinstance(effective, dict):
        raise InvalidOutput("Julia effectivecontrols must be a table")
    keywords = effective.get("solver_keywords", {})
    if not isinstance(keywords, dict):
        raise InvalidOutput("Julia solver_keywords must be a table")
    adaptive = effective.get("adaptive") is True
    if (profile == "candidate" and analysis == "td"
            and case.get("candidate_strategy", {}).get("td") == "lte" and not adaptive):
        raise InvalidOutput("catalog LTE strategy requires actual adaptive solver controls")
    unused = [key for key in controls if key in ("reltol", "atol")
              and case.get("nonlinear") is False and effective.get("adaptive") is False]
    keyword_names = {"maxstep": ("maxstep",),
                     "reltol": ("reltol",) if adaptive else ("rtol", "reltol"),
                     "atol": ("abstol", "vntol") if adaptive else ("atol",)}
    # A convergence reference is meaningless if a requested refinement was silently ignored.
    for key, value in controls.items():
        if key in unused:
            continue
        reported = [(f"actual solver keyword {name}", keywords[name])
                    for name in keyword_names.get(key, ()) if name in keywords]
        if not reported and key in effective:
            reported = [(f"effective {key}", effective[key])]
        if not reported:
            raise InvalidOutput(f"Julia effective {key} does not confirm requested {value:g}")
        for label, actual in reported:
            try:
                actual = finite_positive(actual, label)
            except ValueError as exc:
                raise InvalidOutput(str(exc)) from exc
            agrees = (actual <= value * (1 + 1e-10) if key == "maxstep"
                      else math.isclose(actual, value, rel_tol=1e-10))
            if not agrees:
                raise InvalidOutput(f"Julia {label} does not confirm requested {key}={value:g}")
    result.update(cold_wall_seconds=wall, waveform_data=waveform, status="completed",
                  directory=str(directory), requested_controls=controls,
                  effectivecontrols=effective, controls_field=controls_field, unused_controls=unused,
                  process_scope="shared_process_batch" if shared else "fresh_single_request",
                  batch_id=batch_id,
                  first_scope=result.get("first_observed_scope", "first internal solve; load/build excluded"))
    reference = result.get("reference", {})
    if (isinstance(reference, dict) and reference.get("kind") == "analytic"
            and reference.get("independent") is True):
        if reference.get("waveform") != "reference.csv" or not (directory / "reference.csv").is_file():
            raise InvalidOutput("independent analytic result requires a fresh reference.csv artifact")
        result["independent_reference_data"] = read_waveform(directory / "reference.csv", case["probes"], analysis)
    return result


def solve_batch(julia: Path, case: dict[str, Any], analysis: str, directory: Path,
                repetitions: int, timeout: float,
                controls: list[dict[str, float]]) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    if not controls:
        raise ValueError("candidate batch must be nonempty")
    batch_directory = directory / "candidate_batch"
    batch_directory.mkdir(parents=True, exist_ok=True)
    batch_id = str(batch_directory.relative_to(ROOT))
    requests = []
    for index, values in enumerate(controls):
        output = directory / f"candidate_{index}"
        request = prepare_request(case, analysis, output, repetitions, values, "candidate")
        write_request(output / "request.toml", request)
        requests.append(request)
    request_path = batch_directory / "request.toml"
    write_batch_request(request_path, requests, batch_directory)
    batch_path = batch_directory / "batch.toml"
    batch_path.unlink(missing_ok=True)
    failure = None
    try:
        wall = command_run(julia_command(julia, "solve", str(request_path)), batch_directory, timeout)
    except RunFailure as exc:
        failure = exc
        wall = exc.wall_seconds
    outcomes = []
    for index, request in enumerate(requests):
        output = Path(request["output"])
        if not (output / "result.toml").is_file() and failure is not None:
            status = "timeout" if failure.status == "timeout" else "not_completed"
            outcomes.append({"status": status, "detail": f"not completed in batch: {failure}"})
            continue
        try:
            result = read_solve_result(case, analysis, output, repetitions, controls[index],
                                       "candidate", None, batch_index=index + 1,
                                       batch_size=len(requests), batch_id=batch_id)
            outcomes.append(result)
        except RunFailure as exc:
            outcomes.append({"status": exc.status, "detail": str(exc)})
        except (InvalidOutput, ValueError, KeyError, OSError, tomllib.TOMLDecodeError) as exc:
            outcomes.append({"status": "invalid_output", "detail": str(exc)})
    summary = {"batch_id": batch_id, "case": case["name"], "analysis": analysis,
               "scope": "entire fresh batch process; no per-candidate external cold time",
               "external_wall_seconds": wall, "requests": len(requests),
               "completed": sum(item["status"] == "completed" for item in outcomes),
               "request_statuses": [item["status"] for item in outcomes],
               "status": failure.status if failure is not None else "completed",
               "detail": str(failure) if failure is not None else ""}
    if batch_path.is_file():
        try:
            with batch_path.open("rb") as file:
                metadata = tomllib.load(file)
            records = metadata.get("requests", [])
            if metadata.get("status") != "completed" or not isinstance(records, list) or len(records) != len(requests):
                raise InvalidOutput("batch.toml must confirm completion and every requested entry")
            for index, (record, request, outcome) in enumerate(zip(records, requests, outcomes), 1):
                reported_status = record.get("status")
                if reported_status in ("ok", "success", "completed"):
                    reported_status = "completed"
                if (record.get("index") != index or record.get("case") != case["name"]
                        or record.get("analysis") != analysis or record.get("output") != request["output"]
                        or reported_status != outcome["status"]):
                    raise InvalidOutput("batch.toml request descriptors disagree with validated entry artifacts")
            internal = metadata.get("process_internal_seconds")
            if (not isinstance(internal, (int, float)) or isinstance(internal, bool)
                    or not math.isfinite(internal) or internal < 0):
                raise InvalidOutput("batch process_internal_seconds must be finite and nonnegative")
            summary["julia_process_internal_seconds"] = internal
            summary["reported_cold_scope"] = metadata.get("cold_scope", "not reported")
        except (InvalidOutput, ValueError, KeyError, TypeError, OSError, tomllib.TOMLDecodeError) as exc:
            if failure is None:
                summary.update(status="invalid_output", detail=str(exc))
            else:
                summary["detail"] += f"; batch metadata: {exc}"
    elif failure is None:
        summary.update(status="invalid_output", detail="batch command did not produce fresh batch.toml")
    if summary["status"] == "completed":
        errors = [item["status"] for item in outcomes if item["status"] not in ("completed", "unsupported", "cost_guard")]
        if errors:
            summary.update(status="completed_with_errors", detail="request failures retained: " + ", ".join(errors))
        elif any(item["status"] != "completed" for item in outcomes):
            summary["status"] = "completed_with_skips"
    return outcomes, summary


def scales(case: dict[str, Any], analysis: str | None = None) -> tuple[float, float]:
    tolerance = case.get("tolerances", {})
    declared = tolerance.get(analysis, 1e-9) if analysis is not None else 1e-9
    return (finite_positive(tolerance.get("error_atol", tolerance.get("atol", declared)), "error_atol"),
            finite_positive(tolerance.get("error_reltol", tolerance.get("reltol", 1e-6)), "error_reltol"))


def accuracy_status(error: float, reference: dict[str, Any], tolerance: float | None) -> str:
    if tolerance is None:
        return "not_declared"
    if not reference["verified"]:
        return "unverified_reference"
    bound = reference["absolute_bound"]
    if error + bound <= tolerance:
        return "within_declared_tolerance"
    if error - bound > tolerance:
        return "outside_declared_tolerance"
    return "reference_uncertainty_overlaps_tolerance"


def strategy(case: dict[str, Any], analysis: str) -> str:
    mode = case.get("candidate_strategy", {}).get(analysis, "maxstep" if analysis == "td" else "single")
    if mode not in ("maxstep", "single", "direct", "residual", "lte"):
        raise UnsupportedCase(f"unsupported candidate strategy: {mode}")
    if analysis != "td" and mode == "maxstep":
        raise UnsupportedCase("maxstep accuracy sweep is only meaningful for transient analysis")
    if mode == "lte" and (analysis != "td" or case.get("controls", {}).get("adaptive_supported") is not True):
        raise UnsupportedCase("LTE sweep requires declared public adaptive/reltol support for transient analysis")
    return mode


def candidate_controls(case: dict[str, Any], analysis: str) -> list[dict[str, float]]:
    controls = case.get("controls", {})
    reltol = finite_positive(controls.get("reltol", 1e-9), "reltol")
    atol = finite_positive(controls.get("atol", 1e-11), "atol")
    mode = strategy(case, analysis)
    if analysis == "td":
        grid = analysis_grid(case, analysis)
        base = finite_positive(controls.get("maxstep", np.min(np.diff(grid))), "maxstep")
        # Current fixed-step baseline sweeps maxstep, not a fictitious local-error tolerance.
        if mode == "maxstep":
            return [{"maxstep": base * factor, "reltol": reltol, "atol": atol}
                    for factor in (8.0, 4.0, 2.0, 1.0, 0.5, 0.25, 0.125)]
        if mode == "lte":
            factors = (1.0,) if case.get("_single_candidate", False) else (8.0, 4.0, 2.0, 1.0, 0.5, 0.25, 0.125)
            return [{"maxstep": base, "reltol": reltol * factor, "atol": atol} for factor in factors]
        if mode != "single":
            raise UnsupportedCase("baseline transient only supports fixed-maxstep sweep or single observation")
        return [{"maxstep": base, "reltol": reltol, "atol": atol}]
    if mode in ("single", "direct"):
        return [{"reltol": reltol, "atol": atol}]
    return [{"reltol": r, "atol": max(atol * r / reltol, 1e-15)}
            for r in (1e-3, 1e-5, 1e-7, 1e-9, 1e-11)]


def catalog_waveform_path(case: dict[str, Any], directory: Path, filename: Any) -> Path:
    if not isinstance(filename, str) or not filename or Path(filename).name != filename:
        raise InvalidOutput("catalog waveform must be a local filename")
    path = directory / filename
    if path.resolve().parent != directory.resolve() or not path.is_file():
        raise InvalidOutput(f"missing catalog-local waveform: {filename}")
    started_ns = case.get("_catalog_started_ns")
    if started_ns is not None and path.stat().st_mtime_ns < started_ns:
        raise InvalidOutput(f"stale catalog waveform: {filename}")
    return path


def build_reference(julia: Path, case: dict[str, Any], analysis: str, directory: Path,
                    timeout: float, atol: float, reltol: float, catalog_directory: Path) -> dict[str, Any]:
    grid = analysis_grid(case, analysis)
    analytic = case.get("analytic_waveforms", {}).get(analysis)
    source_scale = 0.0
    sources = case.get("sources", {})
    if isinstance(sources, dict):
        for name, source in sources.items():
            if not str(name).lower().startswith("v") or not isinstance(source, dict):
                continue
            try:
                bias = max(abs(float(source.get(key, 0))) for key in ("dc", "offset"))
                amplitude = max(abs(float(source.get(key, 0))) for key in ("amplitude", "ac_peak"))
            except (TypeError, ValueError, OverflowError) as exc:
                raise InvalidOutput("invalid voltage-source scale metadata") from exc
            if not math.isfinite(bias + amplitude):
                raise InvalidOutput("nonfinite voltage-source scale metadata")
            source_scale += bias + amplitude
    def roundoff_allowance(values: np.ndarray) -> tuple[float, float]:
        allowance = 16 * np.finfo(float).eps * max(atol, source_scale, float(np.max(np.abs(values))))
        return allowance, float(np.max(allowance / (atol + reltol * np.abs(values))))
    independent = case.get("independent_waveforms", {})
    if not isinstance(independent, dict):
        raise InvalidOutput("independent_waveforms must be an analysis table")
    if analysis in independent:
        spec = independent[analysis]
        if not isinstance(spec, dict) or spec.get("method") != "independent_scalar_rk4":
            raise InvalidOutput("unsupported or invalid independent numerical reference specification")
        settings = spec.get("settings", {})
        if not isinstance(settings, dict):
            raise InvalidOutput("independent numerical reference settings must be a table")
        try:
            coarse_step = finite_positive(spec["coarse_maxstep"], "independent coarse_maxstep")
            fine_step = finite_positive(spec["fine_maxstep"], "independent fine_maxstep")
            coarse_path = catalog_waveform_path(case, catalog_directory, spec["waveform"])
            fine_path = catalog_waveform_path(case, catalog_directory, spec["finer_waveform"])
        except (KeyError, ValueError) as exc:
            raise InvalidOutput(f"invalid independent numerical reference specification: {exc}") from exc
        if fine_step >= coarse_step or coarse_path.resolve() == fine_path.resolve():
            raise InvalidOutput("independent reference requires distinct coarse/fine files and a smaller fine step")
        coarse = read_waveform(coarse_path, case["probes"], analysis).on_grid(grid)
        fine_values = read_waveform(fine_path, case["probes"], analysis).on_grid(grid)
        absolute_floor, _ = roundoff_allowance(fine_values)
        pointwise_bound = 4 * np.abs(fine_values - coarse) + absolute_floor
        normalized_bound = float(np.max(pointwise_bound / (atol + reltol * np.abs(fine_values))))
        return {"values": fine_values,
                "kind": "independent numerical independent_scalar_rk4; empirical 4x coarse/fine difference, not rigorous",
                "verified": normalized_bound <= 0.01,
                "absolute_bound": float(np.max(pointwise_bound)),
                "normalized_bound": normalized_bound, "refinement_pairs": 1,
                "controls": {"method": spec["method"], "coarse_maxstep": coarse_step,
                             "fine_maxstep": fine_step, "settings": settings},
                "refinement_control": "independent_rk4_maxstep"}
    if analytic:
        path = catalog_waveform_path(case, catalog_directory, analytic)
        waveform = read_waveform(path, case["probes"], analysis)
        values = waveform.on_grid(grid)
        absolute_bound, normalized_bound = roundoff_allowance(values)
        return {"values": values, "kind": "analytic waveform; empirical float64 roundoff allowance",
                "verified": True, "absolute_bound": absolute_bound, "normalized_bound": normalized_bound,
                "refinement_pairs": 0}
    baseline = candidate_controls(case, analysis)
    fine = dict(baseline[-1])
    finer = dict(fine)
    controls = case.get("controls", {})
    reference_reltol = finite_positive(controls.get(
        "reference_reltol", 1e-11 if analysis == "td" else 1e-12), "reference_reltol")
    reference_atol = finite_positive(controls.get(
        "reference_atol", 1e-13 if analysis == "td" else 1e-14), "reference_atol")
    if analysis == "td":
        base_step = finite_positive(controls.get("maxstep", np.min(np.diff(grid))), "maxstep")
        fine["maxstep"] = min(base_step / 16, finite_positive(
            controls.get("reference_maxstep", base_step / 16), "reference_maxstep"))
        finer["maxstep"] = fine["maxstep"] / 2
        fine["reltol"] = finer["reltol"] = reference_reltol
        fine["atol"] = finer["atol"] = reference_atol
    else:
        fine["reltol"], fine["atol"] = reference_reltol * 10, reference_atol * 10
        finer["reltol"], finer["atol"] = reference_reltol, reference_atol
    first = solve(julia, case, analysis, directory / "reference_coarse", 1, timeout, fine, "reference")
    if "independent_reference_data" in first:
        values = first["independent_reference_data"].on_grid(grid)
        absolute_bound, normalized_bound = roundoff_allowance(values)
        return {"values": values, "kind": "analytic independent export; empirical float64 roundoff allowance",
                "verified": True, "absolute_bound": absolute_bound, "normalized_bound": normalized_bound,
                "refinement_pairs": 0}
    if analysis != "td" and {"reltol", "atol"}.issubset(first.get("unused_controls", [])):
        return {"values": first["waveform_data"].on_grid(grid),
                "kind": "direct Julia result; algebraic controls unused, no independent/refined reference",
                "verified": False, "absolute_bound": math.nan, "normalized_bound": math.nan,
                "refinement_pairs": 0, "controls": fine}
    reference_adaptive = analysis == "td" and first.get("effectivecontrols", {}).get("adaptive") is True
    if reference_adaptive:
        finer = {**fine, "reltol": fine["reltol"] / 2}
    second = solve(julia, case, analysis, directory / "reference_fine", 1, timeout, finer, "reference")
    declared_tolerance = case.get("tolerances", {}).get(analysis)
    absolute_goal = (finite_positive(declared_tolerance, "reference absolute precision goal") * 0.01
                     if declared_tolerance is not None else None)
    for pair in range(1, 6):
        if (analysis == "td"
                and (second.get("effectivecontrols", {}).get("adaptive") is True) != reference_adaptive):
            raise InvalidOutput("reference solver changed adaptive semantics between refinement calls")
        a = first["waveform_data"].on_grid(grid)
        b = second["waveform_data"].on_grid(grid)
        delta = error_metrics(a, b, atol, reltol)
        absolute_floor, normalized_floor = roundoff_allowance(b)
        normalized_bound = 4 * delta["normalized_error"] + normalized_floor
        absolute_bound = 4 * delta["absolute_error"] + absolute_floor
        reference = {"values": b, "kind": "two-step convergence; empirical 4x difference, not rigorous",
                     "verified": (absolute_bound <= absolute_goal if absolute_goal is not None
                                  else normalized_bound <= 0.01),
                     "absolute_bound": absolute_bound,
                     "normalized_bound": normalized_bound, "refinement_pairs": pair,
                     "controls": finer, "precision_goal_absolute": absolute_goal,
                     "refinement_control": "reltol" if reference_adaptive else
                         ("maxstep" if analysis == "td" else "algebraic_tolerances")}
        if reference["verified"] or analysis != "td" or pair == 5:
            return reference
        first = second
        key = "reltol" if reference_adaptive else "maxstep"
        finer = {**finer, key: finer[key] / 2}
        second = solve(julia, case, analysis, directory / f"reference_fine_{pair + 1}",
                       1, timeout, finer, "reference")
    raise AssertionError("reference refinement loop must return")


def lt_observations(executable: Path, case: dict[str, Any], analysis: str, profile: str,
                    directory: Path, catalog_directory: Path, repetitions: int, timeout: float,
                    reference: np.ndarray) -> tuple[dict[str, Any], np.ndarray]:
    grid = analysis_grid(case, analysis)
    netlist = physical_netlist(case, analysis, profile, catalog_directory)
    job = Job(case["name"], analysis, netlist, case["probes"], None if analysis == "dc" else grid,
              reference, 0.0, 0.0, "registry")
    samples, waveforms = [], []
    sample_path = directory / profile / "samples.csv"
    sample_path.unlink(missing_ok=True)
    for kind, index in [("first", 0), ("warmup", 0)] + [("warm", n) for n in range(repetitions)]:
        path = directory / profile / f"{kind}_{index}.cir"
        try:
            metrics, raw_values = run_job(executable, job, path, timeout,
                                          check_accuracy=False, resample_output=False)
            raw_axis = metrics.pop("output_axis")
            if analysis != "dc" and raw_axis is None:
                raise InvalidOutput("LTspice waveform is missing the required comparison axis")
            values = Waveform(grid if raw_axis is None else raw_axis, raw_values).on_grid(grid)
            if analysis == "ac" and raw_axis[0] <= 0:
                raise InvalidOutput("LTspice frequency grid must be positive")
            if analysis == "td" and raw_axis[0] < 0:
                raise InvalidOutput("LTspice time grid must be nonnegative")
            metrics["error_v"] = float(np.max(np.abs(values - reference)))
        except subprocess.TimeoutExpired as exc:
            write_table(sample_path, [*samples, {"kind": kind, "index": index, "status": "timeout",
                                               "detail": f"not completed within {timeout:g} s"}])
            raise RunFailure("timeout", f"LTspice not completed within {timeout:g} s: {path}") from exc
        except (RuntimeError, ValueError, OSError) as exc:
            write_table(sample_path, [*samples, {"kind": kind, "index": index, "status": "lt_failed",
                                               "detail": str(exc)}])
            raise RunFailure("lt_failed", str(exc)) from exc
        samples.append({"kind": kind, "index": index, "status": "completed", **metrics})
        waveforms.append(values)
        write_table(sample_path, samples)
    warm = [s for s in samples if s["kind"] == "warm"]
    result = {"lt_first_logged_seconds": samples[0]["simulator_seconds"],
              "lt_first_wall_seconds": samples[0]["wall_seconds"],
              "lt_warm_logged_seconds": statistics.median(s["simulator_seconds"] for s in warm),
              "lt_warm_wall_seconds": statistics.median(s["wall_seconds"] for s in warm),
              "lt_method": warm[-1]["integration_method"],
              "lt_controls": netlist.split(".options ", 1)[1].splitlines()[0]}
    # Accuracy must hold for every observed sample, not a lucky last run.
    return result, np.stack(waveforms)


def julia_fields(result: dict[str, Any]) -> dict[str, Any]:
    return {"julia_cold_wall_seconds": (None if result.get("measurement_mode") == "warm"
                                      else result["cold_wall_seconds"]),
            "julia_process_wall_seconds": result["cold_wall_seconds"],
            "julia_build_seconds": result.get("build_seconds", ""),
            "julia_first_solve_seconds": result["first_seconds"],
            "julia_warm_seconds": result["warm_seconds"],
            "julia_method": result.get("method", "not reported"),
            "julia_grid_kind": result.get("grid_kind", "not reported"),
            "julia_blas_threads": result.get("blas_threads", "not reported"),
            "julia_process_scope": result.get("process_scope", "fresh_single_request"),
            "julia_batch_id": result.get("batch_id", ""),
            "julia_first_scope": result.get("first_scope", "first internal solve; load/build excluded"),
            "julia_controls_field": result.get("controls_field", "not reported"),
            "julia_unused_controls": result.get("unused_controls", []),
            "julia_tolerance_semantics": (
                "adaptive local-error reltol (LTE); absolute tolerance and maxstep cap fixed in the sweep"
                if result.get("effectivecontrols", {}).get("adaptive") is True
                else result.get("effectivecontrols", {}).get(
                    "tolerance_semantics", "baseline algebraic/Newton residual controls; not LTE")),
            "julia_effectivecontrols": result.get("effectivecontrols", {}),
            "candidate_controls": result["requested_controls"]}


def comparison(julia: Path, executable: Path, case: dict[str, Any], analysis: str,
               directory: Path, catalog_directory: Path, repetitions: int,
               timeout: float, band: tuple[float, float], *, batch_candidates: bool = False,
               batch_records: list[dict[str, Any]] | None = None) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    base = {"case": case["name"], "analysis": analysis, "repetitions": repetitions,
            "match_band_lower": band[0], "match_band_upper": band[1],
            "artifact_directory": str(directory.relative_to(ROOT)),
            "ltspice_available": executable.is_file()}
    rows, candidates = [], []
    cold_indices: set[int] = set()
    try:
        if analysis not in ("dc", "ac", "td"):
            raise UnsupportedCase(f"no same-analysis LTspice mapping: {analysis}")
        capabilities = case.get("capabilities", {})
        if isinstance(capabilities, dict) and capabilities.get(analysis) == "unsupported":
            reason = capabilities.get(f"{analysis}_reason", case.get(
                f"{analysis}_reason", "analysis is unsupported by the declared public solver capability"))
            return [{**base, "lt_profile": "not run", "status": "unsupported",
                     "detail": f"Catalog capability declares unsupported: {reason}"}], []
        grid = analysis_grid(case, analysis)
        atol, reltol = scales(case, analysis)
        declared = case.get("tolerances", {}).get(analysis)
        if declared is not None:
            declared = finite_positive(declared, "declared absolute tolerance")
        mode = strategy(case, analysis)
        base.update(error_atol=atol, error_reltol=reltol, candidate_strategy=mode,
                    declared_absolute_tolerance=declared if declared is not None else "")
        reference = build_reference(julia, case, analysis, directory, timeout, atol, reltol,
                                    catalog_directory)
        base.update(reference_kind=reference["kind"], reference_verified=reference["verified"],
                    reference_uncertainty_absolute=reference["absolute_bound"],
                    reference_uncertainty_normalized=reference["normalized_bound"],
                    reference_refinement_pairs=reference.get("refinement_pairs", ""),
                    reference_controls=reference.get("controls", {}),
                    reference_refinement_control=reference.get("refinement_control", ""),
                    reference_precision_goal_absolute=reference.get("precision_goal_absolute", ""))
        sweep = candidate_controls(case, analysis)
        if not executable.is_file():
            index = 3 if mode in ("maxstep", "lte") and len(sweep) > 3 else 0
            sweep = [sweep[index]]
        batched = None
        if batch_candidates and len(sweep) > 1:
            batched, batch_summary = solve_batch(julia, case, analysis, directory, repetitions, timeout, sweep)
            if batch_records is not None:
                batch_records.append(batch_summary)
        for index, controls in enumerate(sweep):
            item = {"case": case["name"], "analysis": analysis, "controls": controls, "index": index,
                    "candidate_strategy": mode}
            try:
                result = (batched[index] if batched is not None else
                          solve(julia, case, analysis, directory / f"candidate_{index}", repetitions,
                                timeout, controls, "candidate"))
                if result.get("status", "completed") != "completed":
                    raise RunFailure(result["status"], result.get("detail", result["status"]))
                metrics = error_metrics(result["waveform_data"].on_grid(grid), reference["values"],
                                        atol, reltol)
                item.update(status="completed", **metrics, **julia_fields(result),
                            **{f"julia_{key}": value for key, value in metrics.items()},
                            julia_accuracy_status=accuracy_status(metrics["absolute_error"], reference, declared))
            except RunFailure as exc:
                item.update(status=exc.status, detail=str(exc))
            except (InvalidOutput, ValueError, KeyError, OSError, tomllib.TOMLDecodeError) as exc:
                item.update(status="invalid_output", detail=str(exc))
            candidates.append(item)
        def measure_cold(item: dict[str, Any]) -> None:
            if not case.get("single_cold_supported", False) or item["index"] in cold_indices:
                return
            output = directory / f"cold_candidate_{item['index']}"
            result = cold_solve(julia, case, analysis, output, timeout, item["controls"])
            metrics = error_metrics(result["waveform_data"].on_grid(grid), reference["values"], atol, reltol)
            item.update(julia_cold_wall_seconds=result["cold_wall_seconds"],
                        julia_cold_first_solve_seconds=result["first_seconds"],
                        julia_cold_scope="fresh process; exactly one analysis; no warmup or repetitions",
                        julia_cold_absolute_error=metrics["absolute_error"],
                        julia_cold_normalized_error=metrics["normalized_error"],
                        julia_cold_artifact_directory=str(output.relative_to(ROOT)))
            cold_indices.add(item["index"])
        if len(candidates) == 1 and candidates[0]["status"] == "completed":
            measure_cold(candidates[0])
        if not executable.is_file():
            item = candidates[0]
            if item["status"] != "completed":
                return [{**base, "lt_profile": "not run", "status": item["status"],
                         "detail": f"LTspice missing; Julia candidate failed: {item.get('detail', '')}"}], candidates
            return [{**base, **{key: value for key, value in item.items() if key.startswith("julia_")},
                     "candidate_controls": item["controls"], "lt_profile": "not run",
                     "status": "julia_only_missing_lt",
                     "detail": f"LTspice executable absent: {executable}; no accuracy-matched speed ratio"}], candidates
        for profile in ("default", "tight"):
            row = {**base, "lt_profile": profile}
            try:
                timing, observed = lt_observations(executable, case, analysis, profile, directory,
                                                   catalog_directory, repetitions, timeout,
                                                   reference["values"])
                errors = [error_metrics(values, reference["values"], atol, reltol) for values in observed]
                metrics = {key: max(e[key] for e in errors) for key in errors[0]}
                row.update(timing, **{f"lt_{key}": value for key, value in metrics.items()})
                row["lt_accuracy_status"] = accuracy_status(metrics["absolute_error"], reference, declared)
                verified = (reference["verified"]
                            and reference["normalized_bound"] <= metrics["normalized_error"] * 0.1)
                row["reference_verified"] = verified
                if (mode in ("direct", "single") or len(candidates) == 1) and candidates[0]["status"] == "completed":
                    row.update({key: value for key, value in candidates[0].items() if key.startswith("julia_")},
                               candidate_controls=candidates[0]["controls"])
                    if mode == "direct":
                        row["direct_solver_accuracy_status"] = (
                            "measured_verified_reference" if reference["verified"]
                            else "measured_unverified_reference")
                chosen, status = matched_candidate(candidates, metrics["normalized_error"],
                                                   *band, verified)
                good_errors = [c["normalized_error"] for c in candidates if c["status"] == "completed"]
                row["sweep_bracketed"] = bool(mode in ("maxstep", "residual", "lte") and len(good_errors) > 1
                                              and min(good_errors) <= metrics["normalized_error"] <= max(good_errors))
                row["status"] = status
                row["candidate_statuses"] = [c["status"] for c in candidates]
                if not good_errors:
                    row["status"] = candidates[0]["status"]
                    row["detail"] = "No Julia candidate completed: " + "; ".join(
                        f"{c['status']}: {c.get('detail', '')}" for c in candidates)
                if chosen is not None:
                    measure_cold(chosen)
                    row.update({key: value for key, value in chosen.items() if key.startswith("julia_")},
                               candidate_controls=chosen["controls"],
                               error_ratio=chosen["normalized_error"] / metrics["normalized_error"])
                    cold_error = chosen.get("julia_cold_normalized_error")
                    if cold_error is not None and not band[0] <= cold_error / metrics["normalized_error"] <= band[1]:
                        raise InvalidOutput("standalone cold waveform does not meet the selected accuracy band")
                    if chosen["julia_warm_seconds"] > 0 and timing["lt_warm_logged_seconds"] > 0:
                        row["lt_logged_over_julia_warm"] = timing["lt_warm_logged_seconds"] / chosen["julia_warm_seconds"]
                    if (isinstance(chosen["julia_cold_wall_seconds"], (int, float))
                            and chosen["julia_cold_wall_seconds"] > 0):
                        row["lt_wall_over_julia_cold"] = timing["lt_warm_wall_seconds"] / chosen["julia_cold_wall_seconds"]
                elif good_errors:
                    row["detail"] = ("No candidate in declared accuracy band; no speed ratio"
                                     if status == "no_match" else
                                     "Reference convergence/uncertainty insufficient; no speed ratio")
                    if mode in ("single", "direct") or len(candidates) == 1:
                        row["detail"] += "; single candidate observation, no tolerance-effect claim"
            except UnsupportedCase as exc:
                row.update(status="unsupported_case", detail=str(exc))
            except RunFailure as exc:
                row.update(status=exc.status, detail=str(exc))
            except (InvalidOutput, ValueError, KeyError, OSError) as exc:
                row.update(status="invalid_output", detail=str(exc))
            rows.append(row)
    except UnsupportedCase as exc:
        rows.append({**base, "lt_profile": "not run", "status": "unsupported_case", "detail": str(exc)})
    except RunFailure as exc:
        rows.append({**base, "lt_profile": "not run", "status": exc.status, "detail": str(exc)})
    except (InvalidOutput, ValueError, KeyError, OSError, tomllib.TOMLDecodeError) as exc:
        rows.append({**base, "lt_profile": "not run", "status": "invalid_output", "detail": str(exc)})
    return rows, candidates


def printable(value: Any) -> str:
    if isinstance(value, (dict, list)):
        return json.dumps(value, sort_keys=True, ensure_ascii=True)
    if isinstance(value, float):
        return format(value, ".9g") if math.isfinite(value) else "undefined"
    return str(value) if value is not None else ""


def write_table(path: Path, rows: list[dict[str, Any]], fields: tuple[str, ...] | None = None) -> None:
    fields = fields or tuple(dict.fromkeys(key for row in rows for key in row))
    if not fields:
        fields = ("case", "analysis", "status", "detail")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows({key: printable(row.get(key, "")) for key in fields} for row in rows)


def write_reports(directory: Path, rows: list[dict[str, Any]], candidates: list[dict[str, Any]],
                  invocation: list[str], metadata: dict[str, Any], docs: Path | None, *,
                  batches: list[dict[str, Any]] | None = None) -> None:
    batches = batches or []
    write_table(directory / "report.csv", rows, FIELDS)
    write_table(directory / "candidates.csv", candidates)
    batch_columns = ("batch_id", "case", "analysis", "status", "requests", "completed",
                     "external_wall_seconds", "julia_process_internal_seconds", "scope",
                     "reported_cold_scope", "request_statuses", "detail")
    write_table(directory / "batches.csv", batches, batch_columns)
    metadata["invocation"] = invocation
    (directory / "manifest.json").write_text(json.dumps(metadata, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    columns = ("case", "analysis", "lt_profile", "status", "lt_absolute_error", "julia_absolute_error",
               "julia_cold_wall_seconds", "julia_warm_seconds", "lt_warm_logged_seconds", "lt_warm_wall_seconds")
    labels = ("Case", "Analysis", "LT profile", "Status", "LT error (V)", "Julia error (V)",
              "Julia cold (s)", "Julia warm (s)", "LT warm log (s)", "LT warm wall (s)")
    batch_summary_columns = ("case", "analysis", "status", "requests", "completed",
                             "external_wall_seconds", "julia_process_internal_seconds", "scope")
    batch_labels = ("Case", "Analysis", "Status", "Requests", "Completed", "Process wall (s)",
                    "Internal time (s)", "Scope")
    notes = (
        ("Circuit scope and execution",
        "Same registry physical circuit, source, initial conditions/UIC and common grid. No extrapolation. "
        "Default selection is at most five small cases with at most 32 estimated unknowns; larger registered "
        "cases require explicit --cases selection. --allow-large explicitly opts into Julia's large-case "
        "execution permission for every candidate/reference request; without it the existing guard remains. "
        "Catalog-declared unsupported capabilities are reported "
        "without launching a known unsupported solve."),
        ("Errors and accuracy matching",
        "Absolute error is max complex magnitude difference (V); real/imaginary errors are separately exported. "
        "Relative error is max per-probe peak-scaled difference; undefined for a zero reference. "
        "Normalized error = max |x-reference|/(error_atol + error_reltol*|reference|). "
        "The analysis-specific declared absolute tolerance supplies error_atol unless explicit error_atol/atol "
        "normalization metadata overrides it; error_reltol defaults to 1e-6. Absolute-tolerance pass/fail flags "
        "include the reported reference uncertainty. "
        "A match requires candidate/LT normalized error inside the declared band; no ratio for no-match, "
        "unverified reference, missing LTspice, unsupported analysis, failed solve or timeout. "
        "Matched means the measured error budgets match, not that either solver necessarily meets the declared "
        "absolute tolerance; separate accuracy flags make that distinction explicit."),
        ("Independent references",
        "Catalog analytic references and explicitly independent solve exports are preferred when available. "
        "Catalog independent_waveforms uses independent scalar RK4 coarse/fine CSVs; the finer waveform is the "
        "numerical reference, never labeled analytic or zero-error. Python recomputes pointwise four times their difference "
        "plus Float64 roundoff and requires normalized uncertainty <=0.01. Both files must be fresh and catalog-local; "
        "invalid specifications fail rather than silently falling back. Producer-reported errors are never used."),
        ("Julia refinement fallback",
        "Two-step reference uncertainty is four times the successive-waveform difference: empirical, not a rigorous "
        "error bound. Transient references start at registry maxstep/16 and /32 and halve the finer step "
        "for up to five successive convergence pairs; insufficient convergence is explicitly unverified. "
        "Reference controls honor catalog reference_reltol/reference_atol, including declared viable Newton "
        "floors for the fixed-step baseline. Fixed-step TD refines maxstep with algebraic controls held fixed; "
        "actual adaptive TD references refine local-error reltol with the step cap and absolute tolerance fixed. DC/AC compares "
        "ten-times-looser algebraic controls against the declared reference controls. If those controls are "
        "explicitly unused and no independent reference is supplied, a direct result is unverified rather "
        "than falsely calling two identical direct solves a convergence check. Nothing silently clamps "
        "a failed requested tolerance or claims tighter residual convergence. "
        "The runner's controls/effective_controls tables are accepted as compatibility aliases for effectivecontrols; their original "
        "field name and actual solver_keywords remain recorded. Used keyword values must agree with requested "
        "controls (maxstep may be smaller for grid alignment); explicitly unused linear Newton controls are listed."),
        ("Reference confidence and floating-point limits",
        "Numerical reference convergence requires an empirical absolute bound <=1% of the declared analysis "
        "tolerance, or <=0.01 normalized when no absolute tolerance is declared. Matching independently requires "
        "normalized reference uncertainty <=10% of the measured LT error target; changed normalization scales "
        "never bypass that confidence check. All references include "
        "an empirical Float64 roundoff allowance of 16*epsilon times the maximum of error_atol, the global "
        "reference peak and declared voltage-source scales, not a certified "
        "conditioning bound. Analytic references supplied by the catalog or an explicitly independent solve "
        "export have zero discretization uncertainty. Producer-reported errors are not substituted for "
        "recomputed waveform errors."),
        ("LTspice observations",
        "LTspice default uses installed numerical defaults plus uncompressed output and disabled artificial "
        "shunts; tight uses reltol=1e-7 abstol=1e-13 vntol=1e-10 chgtol=1e-19 trtol=0.1. "
        "Both keep the registry maxstep. First LT process, warmup and median repeated batch -b observations are "
        "distinct; logged time is LTspice's own quantized timer, zero is below resolution. Wall time includes "
        "application startup/shutdown."),
        ("Julia timing and numerical controls",
        "Every Julia child uses --startup-file=no. BLAS thread counts are recorded "
        "from that child's result metadata when reported; Python does not assume or force one thread. "
        "The current producer measures Julia cold wall in a separate fresh process containing exactly one "
        "analysis, including package load, JIT/compile, build, solve and artifact export; it performs no warmup "
        "or repeated solves. Cold waveform accuracy is checked against the selected matching band. "
        "Warm-measurement process totals are separately recorded as julia_process_wall_seconds and are not "
        "relabeled as cold runs. build_seconds is recorded separately when supplied; first solve excludes "
        "package load, build and export; warm is the median internal solve-only "
        "sample. Cross-scope ratios are explicitly labeled, not equal-work microbenchmarks. "
        "The baseline maxstep strategy sweeps fixed-step limits; its reltol/atol are algebraic/Newton residual "
        "controls, not LTE. Catalog lte strategy requires declared public adaptive/reltol support and verified "
        "actual adaptive controls; it sweeps genuine local-error reltol while maxstep cap and atol stay fixed. "
        "Actual tolerance semantics are recorded per candidate. DC/AC default to one candidate observation; direct-linear unused "
        "controls do not imply any tolerance effect. Algebraic tolerance sweeps run only when the catalog "
        "explicitly declares candidate_strategy='residual'. By default each candidate is a separate fresh Julia process."),
        ("Shared-process batches",
        "--batch-candidates sends multiple candidates to one fresh child with shared JIT; external process wall "
        "is recorded once per batch in batches.csv and the aggregate table, never copied into per-level cold "
        "columns. Batched levels retain actual internal first/build/warm samples. Selected controls get an "
        "independent single-analysis cold process when supported; only that separate observation can supply "
        "a per-level cold time and LT-wall/Julia-cold ratio. Timeout/failed batches retain only fresh completed entry artifacts; "
        "unfinished entries are explicitly not completed."),
        ("Artifacts and failure semantics",
        "--single-candidate disables maxstep/residual/LTE sweeps for a one-observation physics/protocol smoke; "
        "reference checks and the declared matching band are never bypassed. "
        "All raw logs, RAW files, netlists, Julia requests/results and candidate failures are retained in ignored "
        "benchmark/results/ltspice/runs; reruns remove only named stale output files. Full report.csv preserves all "
        "errors, uncertainty, controls, first/warm timings, matching bands, ratios and failure reasons. "
        "candidates.csv and batches.csv retain complete sweep and process details.")
    )
    reproduction_command = f"cd {shlex.quote(str(ROOT))} && {shlex.join(invocation)}"
    headings = "".join(f"<th>{html.escape(label)}</th>" for label in labels)
    body = "".join("<tr>" + "".join(f"<td>{html.escape(printable(row.get(c, '')))}</td>"
                                  for c in columns) + "</tr>" for row in rows)
    batch_table = ("<h2>Shared-process candidate batches</h2><table><tr>"
                   + "".join(f"<th>{html.escape(label)}</th>" for label in batch_labels)
                   + "</tr>" + "".join("<tr>" + "".join(
                       f"<td>{html.escape(printable(batch.get(column, '')))}</td>" for column in batch_summary_columns)
                                      + "</tr>" for batch in batches) + "</table>") if batches else ""
    document = ('<!doctype html><html lang="en"><meta charset="utf-8">'
                '<title>Registry LTspice / Julia comparison</title>'
                '<style>body{font:14px system-ui;margin:24px}table{border-collapse:collapse}'
                'td,th{border:1px solid #ccd;padding:6px}th{background:#eef}</style>'
                '<h1>Registry LTspice / Julia comparison</h1>'
                '<h2>Summary</h2><p>Compact timing/error view. See report.csv for full details, '
                'including accuracy flags, uncertainty, controls, ratios and failure reasons.</p>'
                f'<table><thead><tr>{headings}</tr></thead><tbody>{body}</tbody></table>'
                + batch_table +
                "".join(f"<h2>{html.escape(title)}</h2><p>{html.escape(text)}</p>" for title, text in notes) +
                f'<h2>Reproduction</h2><pre>{html.escape(reproduction_command)}</pre>'
                '<p><a href="report.csv">report.csv</a>; <a href="candidates.csv">candidate sweep</a>; '
                '<a href="batches.csv">batch process scopes</a>; <a href="manifest.json">reproduction manifest</a></p></html>')
    (directory / "report.html").write_text(document, encoding="utf-8")
    if docs is not None:
        def markdown(value: Any) -> str:
            return html.escape(printable(value)).replace("|", "&#124;").replace("\n", "<br>")
        table = "| " + " | ".join(labels) + " |\n| " + " | ".join("---" for _ in columns) + " |\n"
        table += "".join("| " + " | ".join(markdown(row.get(c, "")) for c in columns) + " |\n" for row in rows)
        if batches:
            table += "\n## Shared-process candidate batches\n\n"
            table += "| " + " | ".join(batch_labels) + " |\n| " + " | ".join("---" for _ in batch_summary_columns) + " |\n"
            table += "".join("| " + " | ".join(markdown(batch.get(c, "")) for c in batch_summary_columns)
                             + " |\n" for batch in batches)
        docs.parent.mkdir(parents=True, exist_ok=True)
        docs.write_text("# LTspice / Julia registry comparison\n\nGenerated by "
                        "`benchmark/ltspice/compare.py`; rerun the command below to regenerate.\n\n"
                        + "## Summary\n\nCompact timing/error view; detailed `report.csv` preserves all "
                        "accuracy flags, uncertainty, controls, ratios and failure reasons.\n\n" + table
                        + "\n\n" + "\n\n".join(f"## {title}\n\n{text}" for title, text in notes)
                        + "\n\n## Reproduction\n\n```sh\n" + reproduction_command + "\n```\n"
                        + "\nArtifacts: `benchmark/results/ltspice/report.csv`, `report.html`, "
                        "`candidates.csv`, `batches.csv`, `manifest.json`, and `runs/`.\n", encoding="utf-8")


def parser() -> argparse.ArgumentParser:
    result = argparse.ArgumentParser(description=__doc__)
    result.add_argument("--julia", required=True, type=Path)
    result.add_argument("--ltspice", type=Path, default=DEFAULT_EXECUTABLE)
    result.add_argument("--cases", nargs="+", help="registry names (comma/space separated), or all; default five small cases")
    result.add_argument("--analyses", nargs="+", help="dc/ac/td (comma/space separated); default all registry analyses")
    result.add_argument("--single-candidate", action="store_true",
                        help="physics/protocol smoke: one candidate, no maxstep/residual/LTE sweep")
    result.add_argument("--batch-candidates", action="store_true",
                        help="one shared-JIT Julia process per multi-candidate sweep; aggregate wall only")
    result.add_argument("--allow-large", action="store_true",
                        help="explicitly permit selected large cases; otherwise Julia's cost guard remains")
    result.add_argument("--repetitions", type=int, default=3)
    result.add_argument("--timeout", type=float, default=120.0, help="per process seconds, not whole-suite timeout")
    result.add_argument("--match-band", nargs=2, type=float, default=(0.5, 2.0), metavar=("LOWER", "UPPER"))
    return result


def environment_metadata(executable: Path) -> dict[str, Any]:
    metadata: dict[str, Any] = {"project": str(ROOT), "ltspice_present": executable.is_file()}
    try:
        commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True,
                                check=False, timeout=5)
        metadata["git_commit"] = commit.stdout.decode().strip() if commit.returncode == 0 else "unavailable"
    except (OSError, subprocess.TimeoutExpired):
        metadata["git_commit"] = "unavailable"
    plist = executable.parent.parent / "Info.plist"
    if plist.is_file():
        try:
            with plist.open("rb") as file:
                metadata["ltspice_version"] = plistlib.load(file).get("CFBundleShortVersionString", "unreported")
        except (OSError, plistlib.InvalidFileException, ValueError):
            metadata["ltspice_version"] = "unreported"
    return metadata


def main(argv: list[str] | None = None) -> int:
    args = parser().parse_args(argv)
    if args.repetitions < 1:
        parser().error("--repetitions must be positive")
    try:
        finite_positive(args.timeout, "timeout")
        lower, upper = (finite_positive(value, "match band") for value in args.match_band)
    except ValueError as exc:
        parser().error(str(exc))
    if not lower <= 1 <= upper:
        parser().error("match band must include 1")
    directory = ROOT / "benchmark/results/ltspice"
    directory.mkdir(parents=True, exist_ok=True)
    rows, candidates, batches = [], [], []
    invocation = [sys.executable, str(Path(__file__).relative_to(ROOT)),
                  *(sys.argv[1:] if argv is None else argv)]
    metadata = {"platform": platform.platform(), "python": sys.version, "numpy": np.__version__,
                "julia": str(args.julia), "ltspice": str(args.ltspice), "timeout": args.timeout,
                "repetitions": args.repetitions, "match_band": [lower, upper],
                "single_candidate": args.single_candidate,
                "batch_candidates": args.batch_candidates,
                "allow_large": args.allow_large,
                "julia_startup_file": "disabled",
                "blas_thread_environment": {key: os.environ.get(key) for key in (
                    "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLAS_NUM_THREADS",
                    "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS")},
                **environment_metadata(args.ltspice)}
    try:
        catalog, catalog_directory = load_catalog(args.julia, directory / "runs", args.timeout)
        requested = [part for arg in (args.cases or []) for part in arg.split(",") if part]
        if requested == ["all"]:
            selected = catalog
        elif requested:
            lookup = {case["name"]: case for case in catalog}
            selected = [lookup[name] for name in dict.fromkeys(requested) if name in lookup]
            rows.extend({"case": name, "analysis": "not run", "lt_profile": "not run",
                         "status": "unsupported_case", "detail": "name absent from registry"}
                        for name in requested if name not in lookup)
        else:
            small = [case for case in catalog if not case.get("large", False)
                     and case.get("estimated_unknowns", 0) <= 32]
            selected = [case for case in small if case.get("default", False)]
            if not selected:
                selected = small[:5]
            selected = selected[:5]
            metadata["default_max_estimated_unknowns"] = 32
            if not selected:
                rows.append({"case": "default-selection", "status": "unsupported_case",
                             "detail": "no small default cases; select registered names explicitly with --cases"})
        metadata["selected_cases"] = [case["name"] for case in selected]
        requested_analyses = [part for arg in (args.analyses or []) for part in arg.split(",") if part]
        metadata["selected_analyses"] = requested_analyses or "all"
        for case in selected:
            analyses = case.get("analyses", [])
            if not analyses:
                rows.append({"case": case["name"], "status": "unsupported_case",
                             "detail": "registry has no analyses"})
            chosen_analyses = list(dict.fromkeys(requested_analyses)) if requested_analyses else analyses
            for analysis in chosen_analyses:
                if analysis not in analyses:
                    rows.append({"case": case["name"], "analysis": analysis, "lt_profile": "not run",
                                 "status": "unsupported_case", "detail": "analysis absent from registry case"})
                    continue
                run_case = {**case, "allow_large": args.allow_large}
                if args.single_candidate:
                    original_strategy = case.get("candidate_strategy", {}).get(
                        analysis, "maxstep" if analysis == "td" else "single")
                    if original_strategy in ("maxstep", "residual"):
                        run_case = {**run_case, "candidate_strategy": {
                            **case.get("candidate_strategy", {}), analysis: "single"}}
                    elif original_strategy == "lte":
                        run_case = {**run_case, "_single_candidate": True}
                arguments = (args.julia, args.ltspice, run_case, analysis,
                             directory / "runs" / safe_name(case["name"]) / safe_name(analysis),
                             catalog_directory, args.repetitions, args.timeout, (lower, upper))
                if args.batch_candidates:
                    result, sweep = comparison(*arguments, batch_candidates=True, batch_records=batches)
                else:
                    result, sweep = comparison(*arguments)
                rows.extend(result)
                candidates.extend(sweep)
                print(f"{case['name']}/{analysis}: " + ", ".join(r["status"] for r in result), flush=True)
                write_reports(directory, rows, candidates, invocation, metadata, None, batches=batches)
    except RunFailure as exc:
        rows.append({"case": "catalog", "status": exc.status, "detail": str(exc)})
    except (InvalidOutput, ValueError, KeyError, OSError, tomllib.TOMLDecodeError) as exc:
        rows.append({"case": "catalog", "status": "invalid_output", "detail": str(exc)})
    write_reports(directory, rows, candidates, invocation, metadata, ROOT / "docs/benchmarks/ltspice-registry-report.md", batches=batches)
    print(f"Reports: {directory / 'report.csv'}, {directory / 'report.html'}", flush=True)
    nonfatal = {"matched", "no_match", "unverified_reference", "julia_only_missing_lt",
                "unsupported_case", "unsupported", "cost_guard"}
    return int(any(row["status"] not in nonfatal for row in rows)
               or any(candidate["status"] not in ("completed", "unsupported", "cost_guard") for candidate in candidates)
               or any(batch["status"] not in ("completed", "completed_with_skips") for batch in batches))


if __name__ == "__main__":
    raise SystemExit(main())
