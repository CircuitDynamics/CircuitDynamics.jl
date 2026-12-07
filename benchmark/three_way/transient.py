"""Transient LC ladder: CircuitDynamics.jl vs LTspice.

A 0 -> 1 V pulse (5 ns edges, 2 us wide) drives an N-section ladder between 50 ohm
terminations; .tran runs 5 us with a 1 ns maximum step. Both tools simulate the
same deck. Usage: python transient.py [--sections 1000] [--reps 5] [--julia JULIA]
"""
import argparse, json, re, statistics, subprocess, sys, tempfile, time
from pathlib import Path
import numpy as np
from spicelib import RawRead

HERE = Path(__file__).parent
LTSPICE = "/Applications/LTspice.app/Contents/MacOS/LTspice"


L_SEC, C_SEC = 100e-9, 40e-12  # 50 ohm, 2 ns per section


def deck(n: int, l: float = L_SEC, c: float = C_SEC) -> str:
    lines = ["* LC ladder transient", "V1 src 0 PULSE(0 1 0 5n 5n 2u 10u)", "RS src n0 50"]
    for k in range(n):
        lines += [f"L{k} n{k} n{k + 1} {l:g}", f"C{k} n{k + 1} 0 {c:g}"]
    lines += [f"RL n{n} 0 50", ".tran 1n 5u 0 1n", ".end"]
    return "\n".join(lines) + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sections", type=int, default=1000)
    ap.add_argument("--reps", type=int, default=5)
    ap.add_argument("--julia", default="julia")
    ap.add_argument("--ltspice", default=LTSPICE)
    a = ap.parse_args()
    work = Path(tempfile.mkdtemp())
    cir = work / "lad.cir"
    cir.write_text(deck(a.sections))
    out = subprocess.run([a.julia, f"--project={HERE.parents[1]}", str(HERE / "run_transient_circuitdynamics.jl"),
                          str(cir), str(work / "cd.tsv"), str(a.reps)], capture_output=True, text=True, check=True).stdout
    _, cold, warm = re.search(r"RESULT (\d+) (\S+) (\S+)", out).groups()
    wall, logged = [], []
    for _ in range(a.reps):
        t = time.perf_counter()
        subprocess.run([a.ltspice, "-b", str(cir)], capture_output=True)
        wall.append(time.perf_counter() - t)
        log = (work / "lad.log").read_bytes().decode("utf-8", "ignore").replace("\x00", "")
        logged.append(float(re.search(r"Total elapsed time: ([\d.]+)", log).group(1)))
    raw = RawRead(str(work / "lad.raw"))
    t, v = np.abs(raw.get_trace("time").get_wave()), raw.get_trace(f"V(n{a.sections})").get_wave()
    d = np.loadtxt(work / "cd.tsv")
    row = dict(sections=a.sections, circuitdynamics_s=float(warm), circuitdynamics_first_call_s=float(cold),
               ltspice_wall_s=statistics.median(wall), ltspice_logged_s=statistics.median(logged),
               max_abs_vout_diff=float(np.max(np.abs(np.interp(d[:, 0], t, v) - d[:, 1]))))
    print(json.dumps(row, indent=2))
    (HERE / f"transient_results_{a.sections}.json").write_text(json.dumps(row, indent=2) + "\n")


if __name__ == "__main__":
    sys.exit(main())
