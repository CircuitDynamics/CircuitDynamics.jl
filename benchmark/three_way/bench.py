"""Three-way timing: CircuitDynamics.jl vs scikit-rf vs LTspice on an LC ladder AC sweep.

Usage: python benchmark/three_way/bench.py [--sizes 10 100 1000] [--reps 7]
Requires scikit-rf, numpy, an LTspice install, and Julia (see --julia / --ltspice).
"""
from __future__ import annotations

import argparse
import json
import os
import platform
import re
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import skrf

sys.path.insert(0, str(Path(__file__).parent))
import deck as W  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
JULIA = "/Applications/Julia-1.11.app/Contents/Resources/julia/bin/julia"
LTSPICE = "/Applications/LTspice.app/Contents/MacOS/LTspice"


def time_skrf(n: int, reps: int):
    freq = skrf.Frequency.from_f(W.frequencies(), unit="hz")
    media = skrf.media.DefinedGammaZ0(freq, z0=W.Z0)

    def build():
        section = media.inductor(W.L_SEC) ** media.shunt_capacitor(W.C_SEC)
        net = section
        for _ in range(n - 1):
            net = net ** section
        return net

    build()  # warm
    samples = []
    for _ in range(reps):
        t = time.perf_counter()
        net = build()
        samples.append(time.perf_counter() - t)
    return statistics.median(samples), net.s[:, 1, 0]


def parse_ltspice_log(text: str):
    m = re.search(r"Total elapsed time:\s*([0-9.eE+-]+)\s*seconds", text)
    return float(m.group(1)) if m else float("nan")


def time_ltspice(path: Path, reps: int, exe: str):
    walls, logged = [], []
    for _ in range(reps):
        for suffix in (".raw", ".log"):
            path.with_suffix(suffix).unlink(missing_ok=True)
        t = time.perf_counter()
        subprocess.run([exe, "-b", str(path)], capture_output=True, check=True, timeout=600)
        walls.append(time.perf_counter() - t)
        data = path.with_suffix(".log").read_bytes()
        text = data.decode("utf-16", errors="replace") if b"\x00" in data else data.decode(errors="replace")
        logged.append(parse_ltspice_log(text))
    return statistics.median(walls), statistics.median(logged)


def ltspice_s21(path: Path):
    from spicelib import RawRead  # optional: pip install spicelib
    raw = RawRead(str(path.with_suffix(".raw")))
    f = np.real(raw.get_trace("frequency").get_wave())
    v = raw.get_trace(f"V(n{path.stem.split('_')[1]})").get_wave()
    return f, 2 * v


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sizes", type=int, nargs="+", default=[10, 100, 1000])
    ap.add_argument("--reps", type=int, default=7)
    ap.add_argument("--julia", default=JULIA)
    ap.add_argument("--ltspice", default=LTSPICE)
    ap.add_argument("--out", type=Path, default=Path(__file__).parent / "results.json")
    args = ap.parse_args()

    work = Path(tempfile.mkdtemp(prefix="three_way_"))
    for n in args.sizes:
        (work / f"ladder_{n}.cir").write_text(W.spice_deck(n))

    jl = subprocess.run([args.julia, "--startup-file=no", f"--project={ROOT}",
                         str(Path(__file__).parent / "run_circuitdynamics.jl"),
                         str(work), str(args.reps), *map(str, args.sizes)],
                        capture_output=True, text=True, check=True, env={**os.environ, "OPENBLAS_NUM_THREADS": "1"})
    jl_times = {int(a): (float(b), float(c)) for a, b, c in
                (l.split()[1:] for l in jl.stdout.splitlines() if l.startswith("RESULT"))}

    rows = []
    for n in args.sizes:
        sk_t, sk_s21 = time_skrf(n, args.reps)
        lt_wall, lt_log = time_ltspice(work / f"ladder_{n}.cir", args.reps, args.ltspice)
        data = np.loadtxt(work / f"cd_{n}.tsv")
        cd_s21 = 2 * (data[:, 1] + 1j * data[:, 2])
        err = float(np.max(np.abs(cd_s21 - sk_s21)))
        row = dict(sections=n, points=len(W.frequencies()),
                   circuitdynamics_s=jl_times[n][1], circuitdynamics_first_call_s=jl_times[n][0],
                   scikit_rf_s=sk_t, ltspice_wall_s=lt_wall, ltspice_logged_s=lt_log,
                   max_abs_s21_diff_cd_vs_skrf=err)
        try:
            f, lt = ltspice_s21(work / f"ladder_{n}.cir")
            row["max_abs_s21_diff_ltspice_vs_skrf"] = float(np.max(np.abs(lt - sk_s21))) if len(lt) == len(sk_s21) else None
        except Exception as exc:  # spicelib not installed: timings still reported
            row["ltspice_accuracy_note"] = str(exc)
        rows.append(row)
        print(json.dumps(row))

    args.out.write_text(json.dumps(dict(
        host=platform.platform(), machine=platform.machine(), python=platform.python_version(),
        skrf=skrf.__version__, reps=args.reps, rows=rows), indent=2))
    print("\n| Sections | CircuitDynamics.jl (ms) | scikit-rf (ms) | LTspice process (ms) | LTspice logged (ms) |")
    print("|---:|---:|---:|---:|---:|")
    for r in rows:
        print(f"| {r['sections']} | {r['circuitdynamics_s']*1e3:.2f} | {r['scikit_rf_s']*1e3:.2f} | "
              f"{r['ltspice_wall_s']*1e3:.0f} | {r['ltspice_logged_s']*1e3:.1f} |")


if __name__ == "__main__":
    main()
