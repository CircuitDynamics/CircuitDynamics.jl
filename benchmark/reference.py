"""Generate scikit-rf numerical oracles and time matched allocating workloads."""

from __future__ import annotations

import argparse
import gc
import os
import platform
import statistics
import subprocess
import time
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"

import numpy as np
import scipy
import skrf
from skrf import network as rf
from skrf.network import cascade_2port_s

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "benchmark" / "results"


def fixture(ports: int, count: int) -> tuple[np.ndarray, np.ndarray]:
    s = np.empty((count, ports, ports), dtype=np.complex128)
    z0 = np.empty((count, ports), dtype=np.complex128)
    for k in range(count):
        for i in range(ports):
            z0[k, i] = 35 + 9 * (i + 1) + 2 * (k + 1) + 1j * (3 * (i + 1) - 4)
            for j in range(ports):
                s[k, i, j] = 0.03 * (i + 1) / (j + k + 2) + 0.02j * (j - i + k + 1)
    return s, z0


def write_array(file, key: str, values: np.ndarray) -> None:
    a = np.asarray(values)
    if a.ndim == 3:
        a = a.transpose(1, 2, 0)
    elif a.ndim == 2:
        a = a.T
    flat = a.ravel(order="F")
    text = "\t".join(f"{x.real:.17g},{x.imag:.17g}" for x in flat)
    file.write(f"{key}\t{text}\n")


def oracles() -> None:
    with (RESULTS / "reference.tsv").open("w") as file:
        for p in (1, 2, 3, 4):
            s, z0 = fixture(p, 3)
            write_array(file, f"input_s_{p}", s)
            write_array(file, f"input_z0_{p}", z0)
            for definition in ("power", "pseudo", "traveling"):
                suffix = f"{p}_{definition}"
                z = rf.s2z(s, z0, s_def=definition)
                y = rf.s2y(s, z0, s_def=definition)
                write_array(file, f"s2z_{suffix}", z)
                write_array(file, f"s2y_{suffix}", y)
                write_array(file, f"z2s_{suffix}", rf.z2s(z, z0, s_def=definition))
                write_array(file, f"y2s_{suffix}", rf.y2s(y, z0, s_def=definition))
                network = skrf.Network(f=[1e9, 2e9, 3e9], s=s, z0=z0, s_def=definition)
                network.renormalize(75, s_def="power")
                write_array(file, f"renormalize_{suffix}", network.s)
        a, _ = fixture(2, 3)
        b = a * (0.7 + 0.2j)
        write_array(file, "cascade", cascade_2port_s(a, b))
        write_array(file, "s2t", rf.s2t(a))
        aa = skrf.Network(f=[1e9, 2e9, 3e9], s=a, z0=50)
        bb = skrf.Network(f=[1e9, 2e9, 3e9], s=b, z0=75)
        write_array(file, "mismatched_cascade", rf.cascade(aa, bb).s)
        s4, _ = fixture(4, 3)
        write_array(file, "innerconnect", rf.innerconnect_s(s4, 1, 2))

    for p in (2, 3):
        s, _ = fixture(p, 3)
        network = skrf.Network(f=[1e9, 2e9, 3e9], s=s, z0=50)
        network.write_touchstone(
            filename=str(RESULTS / f"upstream_{p}"), form="ri", write_z0=False
        )


def measure(function, repeats: int) -> float:
    for _ in range(3):
        function()
    samples = []
    for _ in range(repeats):
        gc.collect()
        start = time.perf_counter_ns()
        result = function()
        samples.append((time.perf_counter_ns() - start) / 1e9)
        assert np.isfinite(result.s if isinstance(result, skrf.Network) else result).all()
        del result
    return statistics.median(samples)


def benchmarks(count: int, repeats: int) -> None:
    x = np.arange(1, count + 1, dtype=np.float64)
    a = np.empty((count, 2, 2), dtype=np.complex128)
    a[:, 0, 0] = 0.1 + 0.01j * np.sin(x / 100)
    a[:, 1, 1] = 0.08 - 0.02j * np.cos(x / 100)
    a[:, 0, 1] = 0.6 + 0.03j
    a[:, 1, 0] = 0.65 - 0.02j
    b = a * (0.7 + 0.1j)
    na = skrf.Network(f=x, s=a, z0=50)
    nb = skrf.Network(f=x, s=b, z0=50)
    timings = {
        "cascade_allocating": measure(lambda: cascade_2port_s(a, b), repeats),
        "network_cascade": measure(lambda: rf.cascade(na, nb), repeats),
        "s2z_allocating": measure(lambda: rf.s2z(a, 50), repeats),
    }
    with (RESULTS / "python.tsv").open("w") as file:
        file.write(f"frequency_count\t{count}\nrepeats\t{repeats}\n")
        file.write(f"python\t{platform.python_version()}\n")
        file.write(f"numpy\t{np.__version__}\nscipy\t{scipy.__version__}\n")
        file.write(f"scikit_rf\t{skrf.__version__}\n")
        revision = subprocess.check_output(
            ["git", "-C", str(ROOT / "upstream" / "scikit-rf"), "rev-parse", "HEAD"],
            text=True,
        ).strip()
        file.write(f"reference_commit\t{revision}\n")
        for key, value in timings.items():
            file.write(f"{key}\t{value:.9g}\n")
            print(f"Python {key}: {value * 1e3:.3f} ms")


def verify_touchstone() -> None:
    for p in (2, 3):
        expected, _ = fixture(p, 3)
        actual = skrf.Network(str(RESULTS / f"julia_{p}.s{p}p"))
        np.testing.assert_allclose(actual.s, expected, rtol=1e-12, atol=1e-12)
        np.testing.assert_array_equal(actual.f, [1e9, 2e9, 3e9])
    print("Julia-written Touchstone files verified with scikit-rf (2 and 3 ports)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--count", type=int, default=100_000)
    parser.add_argument("--repeats", type=int, default=15)
    parser.add_argument("--verify-touchstone", action="store_true")
    args = parser.parse_args()
    if args.count <= 0 or args.repeats <= 0:
        parser.error("count and repeats must be positive")
    RESULTS.mkdir(parents=True, exist_ok=True)
    if args.verify_touchstone:
        verify_touchstone()
    else:
        oracles()
        benchmarks(args.count, args.repeats)
