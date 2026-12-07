"""Plot transient computation time vs ladder size from transient_results_*.json."""
import json, re
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = Path(__file__).parent
rows = sorted((json.loads(p.read_text()) for p in here.glob("transient_results_*.json")), key=lambda r: r["sections"])
n = [r["sections"] for r in rows]
fig, ax = plt.subplots(figsize=(6.5, 4.2))
ax.loglog(n, [r["circuitdynamics_s"] for r in rows], "o-", label="CircuitDynamics.jl")
ax.loglog(n, [r["ltspice_logged_s"] for r in rows], "s-", label="LTspice (logged simulation time)")
ax.set_xlabel("LC ladder sections N (2N elements)")
ax.set_ylabel("Transient computation time [s]")
ax.set_title("5 µs transient, 1 ns max step")
ax.grid(True, which="both", alpha=0.3)
ax.legend()
fig.patch.set_facecolor("white")
fig.tight_layout()
out = here.parents[1] / "docs" / "src" / "assets" / "transient_sweep.png"
fig.savefig(out, dpi=160)
print(out)
