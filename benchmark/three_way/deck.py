"""Shared workload: an N-section LC low-pass ladder between 50 ohm terminations.

Every tool computes the 2-port S21 over the same log-spaced frequency grid:
S21 = 2 V(out) / V(source) for a matched 50 ohm source and load.
"""
import numpy as np

L_SEC = 100e-9  # H per section
C_SEC = 40e-12  # F per section (sqrt(L/C) = 50 ohm)
Z0 = 50.0
F_START = 1e5
PER_DECADE = 100
DECADES = 3.5


def frequencies() -> np.ndarray:
    k = np.arange(int(round(DECADES * PER_DECADE)) + 1)
    return F_START * 10.0 ** (k / PER_DECADE)


def spice_deck(n: int) -> str:
    f_stop = F_START * 10.0 ** DECADES
    lines = [f"* LC ladder, {n} sections", "V1 src 0 DC 0 AC 1", f"RS src n0 {Z0:g}"]
    for k in range(n):
        lines.append(f"L{k} n{k} n{k + 1} {L_SEC:g}")
        lines.append(f"C{k} n{k + 1} 0 {C_SEC:g}")
    lines.append(f"RL n{n} 0 {Z0:g}")
    lines.append(f".ac dec {PER_DECADE} {F_START:g} {f_stop * 1.000001:.12g}")
    lines.append(".end")
    return "\n".join(lines) + "\n"
