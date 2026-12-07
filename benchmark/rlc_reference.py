"""Benchmark scikit-rf series RLC sweeps and save an independently checked oracle."""

from __future__ import annotations

import argparse
import platform
import subprocess

from reference import RESULTS, ROOT, measure, np, scipy, skrf
from skrf.media import DefinedGammaZ0

RESISTANCE = 5.0
INDUCTANCE = 1e-6
CAPACITANCE = 1e-12
REFERENCE = 50.0


def simulate(media: DefinedGammaZ0) -> skrf.Network:
    return media.resistor(RESISTANCE) ** media.inductor(INDUCTANCE) ** media.capacitor(CAPACITANCE)


def combined(media: DefinedGammaZ0) -> skrf.Network:
    omega = 2 * np.pi * media.frequency.f
    impedance = RESISTANCE + 1j * (omega * INDUCTANCE - 1 / (omega * CAPACITANCE))
    # resistor accepts arbitrary complex series impedance; same two-port insertion.
    return media.resistor(impedance)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--count", type=int, default=100_000)
    parser.add_argument("--repeats", type=int, default=15)
    args = parser.parse_args()
    if args.count < 3 or args.repeats <= 0:
        parser.error("count must be at least 3 and repeats must be positive")
    f0 = 1 / (2 * np.pi * np.sqrt(INDUCTANCE * CAPACITANCE))
    frequency = skrf.Frequency.from_f(np.linspace(0.5 * f0, 1.5 * f0, args.count), unit="Hz")
    media = DefinedGammaZ0(frequency, z0=REFERENCE)
    network = simulate(media)
    omega = 2 * np.pi * frequency.f
    z = RESISTANCE + 1j * (omega * INDUCTANCE - 1 / (omega * CAPACITANCE))
    transmission = 2 * REFERENCE / (2 * REFERENCE + z)
    reflection = z / (2 * REFERENCE + z)
    for i in (0, 1):
        np.testing.assert_allclose(network.s[:, i, i], reflection, rtol=1e-12, atol=1e-13)
        np.testing.assert_allclose(network.s[:, i, 1 - i], transmission, rtol=1e-12, atol=1e-13)
    np.testing.assert_allclose(combined(media).s, network.s, rtol=1e-12, atol=1e-13)

    timings = {
        "rlc_composed": measure(lambda: simulate(media), args.repeats),
        "rlc_combined": measure(lambda: combined(media), args.repeats),
    }
    RESULTS.mkdir(parents=True, exist_ok=True)
    network.write_touchstone(filename=str(RESULTS / "upstream_rlc"), form="ri", write_z0=False)
    with (RESULTS / "python_rlc.tsv").open("w") as file:
        for key, value in (
            ("frequency_count", args.count), ("repeats", args.repeats),
            ("resistance", RESISTANCE), ("inductance", INDUCTANCE),
            ("capacitance", CAPACITANCE), ("reference", REFERENCE),
            ("start_hz", frequency.f[0]), ("stop_hz", frequency.f[-1]),
            ("python", platform.python_version()), ("numpy", np.__version__),
            ("scipy", scipy.__version__), ("scikit_rf", skrf.__version__),
        ):
            file.write(f"{key}\t{value}\n")
        revision = subprocess.check_output(
            ["git", "-C", str(ROOT / "upstream" / "scikit-rf"), "rev-parse", "HEAD"], text=True
        ).strip()
        file.write(f"reference_commit\t{revision}\n")
        for key, value in timings.items():
            file.write(f"{key}\t{value:.9g}\n")
            print(f"Python {key}: {value * 1000:.3f} ms")
    print(f"RLC oracle: {args.count} samples, f0={f0 / 1e6:.6f} MHz; all four S entries checked")


if __name__ == "__main__":
    main()
