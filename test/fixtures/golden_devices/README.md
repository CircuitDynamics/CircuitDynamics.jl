# Device golden references (LTspice)

Thirteen small SPICE decks exercising every SPICE device model of
`run_netlist` (diode incl. breakdown, NPN/PNP Gummel–Poon, level-1 NMOS/PMOS
with body effect and source/drain swap, JFET, smooth switch, B sources) in DC
sweeps, AC and adaptive transient analysis. The reference values are **not
CircuitDynamics snapshots**: they come from LTspice XVII batch runs (`LTspice -b`) of
the same deck with tight options (DC/AC: `reltol=1e-9 abstol=1e-15
vntol=1e-12`; TD: `reltol=1e-7 trtol=0.1` with TMAX divided by 50, then
linearly interpolated onto the deck's `.tran` grid) and Float64 output
(`plotwinsize=0 numdgt=15`). Each fixture records its provenance.

`test/regression/device_goldens.jl` runs each deck as committed and requires,
per probe, `max |CircuitDynamics − LTspice| ≤ tolerance`, where
`tolerance = max(4 × measured discrepancy, atol_floor + rtol_floor·max|ref|)`
(both recorded). The measured discrepancies are the model/solver agreement at
generation: 1e-18–1e-8 A for the MOS/JFET/B DC curves, ≤ 7e-7 V for the diode
and BJT DC operating points, 2e-5 A at 1 A for the PNP's high-injection end,
1.5e-6 relative for the BJT AC gain, and 1e-4–6e-4 V for the transient
waveforms (CircuitDynamics at the deck's `reltol=1e-6`).

Regenerate (needs LTspice at `/Applications/LTspice.app` or `$LTSPICE`):

```sh
OPENBLAS_NUM_THREADS=1 julia --startup-file=no --project=. benchmark/parity/goldens.jl
```
