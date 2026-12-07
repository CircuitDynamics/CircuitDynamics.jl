"""Compare recorded matched workload medians; optionally enforce a speedup threshold."""

from __future__ import annotations

import argparse
import math
from pathlib import Path


def read_results(path: Path) -> dict[str, str]:
    return dict(line.rstrip("\n").split("\t", 1) for line in path.read_text().splitlines())


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--min-speedup", type=float, default=0.0)
    parser.add_argument("--rlc", action="store_true", help="compare end-to-end RLC resonator sweeps")
    args = parser.parse_args()
    if not math.isfinite(args.min_speedup) or args.min_speedup < 0:
        parser.error("min-speedup must be finite and nonnegative")
    directory = Path(__file__).resolve().parent / "results"
    suffix = "_rlc" if args.rlc else ""
    python = read_results(directory / f"python{suffix}.tsv")
    julia = read_results(directory / f"julia{suffix}.tsv")
    for key in ("frequency_count", "repeats"):
        if python[key] != julia[key]:
            raise ValueError(f"benchmark configuration mismatch: {key}")
    if args.rlc:
        for key in ("resistance", "inductance", "capacitance", "reference", "start_hz", "stop_hz"):
            py, jl = float(python[key]), float(julia[key])
            if not math.isfinite(py) or not math.isfinite(jl) or not math.isclose(py, jl, rel_tol=1e-14):
                raise ValueError(f"RLC configuration mismatch: {key}")
    print(f"{python['frequency_count']} frequencies, {python['repeats']} warmed samples")
    print("| Workload | Python (ms) | Julia (ms) | Speedup |")
    print("|---|---:|---:|---:|")
    workloads = ("rlc_composed", "rlc_combined") if args.rlc else (
        "cascade_allocating", "network_cascade", "s2z_allocating"
    )
    for key in workloads:
        py, jl = float(python[key]), float(julia[key])
        if not math.isfinite(py) or not math.isfinite(jl) or py <= 0 or jl <= 0:
            raise ValueError(f"invalid timing for {key}")
        speedup = py / jl
        print(f"| {key} | {py * 1000:.3f} | {jl * 1000:.3f} | {speedup:.2f}x |")
        if speedup < args.min_speedup:
            raise AssertionError(f"{key}: {speedup:.2f}x < required {args.min_speedup:.2f}x")
    if not args.rlc:
        print(f"In-place Julia cascade: {float(julia['cascade_inplace']) * 1000:.3f} ms")
        print("In-place timing is not used for the allocating-to-allocating speedup ratios.")


if __name__ == "__main__":
    main()
