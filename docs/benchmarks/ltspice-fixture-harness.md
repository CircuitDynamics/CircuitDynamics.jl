# LTspice fixture harness

This harness exports the circuit benchmark fixtures
([`circuit-fixtures.md`](circuit-fixtures.md)) and the full and Krylov-reduced
transmission-line workload to LTspice and compares waveforms and timings. The
native macOS LTspice 17.0.42 runs netlists in batch mode:

```sh
/Applications/LTspice.app/Contents/MacOS/LTspice -b /absolute/path/circuit.cir
```

No GUI automation, Wine or preference changes are needed. `spicelib` reads the binary RAW results;
Python's `subprocess` launches the installed simulator directly.

## Reproduce

Use Julia 1.11+ and Python 3.11+ (for standard-library `tomllib`). Install only
the optional benchmark dependencies into the existing virtual environment:

```sh
.venv/bin/python -m pip install -r benchmark/ltspice_requirements.txt
OPENBLAS_NUM_THREADS=1 \
  /Applications/Julia-1.11.app/Contents/Resources/julia/bin/julia \
  --startup-file=no --project=. benchmark/ltspice_export.jl \
  benchmark/results/ltspice 3 1000
.venv/bin/python benchmark/ltspice.py --repetitions 3 --line-profile benchmark
```

The LTspice stage requires a completed Julia reference export. The repository's
`.vscode/tasks.json` defines editor tasks for both stages; adjust their
executable paths to the local installation.

The [exporter](../../benchmark/ltspice_export.jl) calls the existing
[circuit fixture benchmark](../../benchmark/circuits.jl) and
[full/Krylov line benchmark](../../examples/experiments/reduced_transmission_line.jl).
It exports their actual parameters, grids, measurements and waveforms; the
[Python runner](../../benchmark/ltspice.py) does not maintain a second set of
hard-coded circuit values.

Output is ignored by Git under `benchmark/results/ltspice/`:

- `references.toml`, reference waveform CSVs, and `julia_circuits/` preserve the
  measured Julia workloads and environment.
- `benchmark/report.html`, `summary.csv`, `samples.csv`, `validation.csv` and
  `results.json` contain the default comparison. The HTML is self-contained,
  with inline waveform overlays, error plots and logarithmic timing charts.
- `benchmark/line_waveforms.svg`, `circuit_waveforms.svg`, `circuit_errors.svg`
  and `timings.svg` are downloadable vector plots. Line panels include all three
  probes, Julia full-order, LTspice, and the last exported Krylov candidate.
  Error curves retain every saved time; no plotting downsampling is used.
- `benchmark/runs/` retains every generated netlist, LTspice log and RAW file,
  including the first observation, one warm-up, and every warmed repetition.
- `benchmark/ltspice_*_td.csv` contains LTspice voltages interpolated onto the
  exact Julia output grids. RAW parsing and interpolation are not timed.

To add or refresh plots using an existing completed run, **without rerunning
either simulator or changing the timing samples**:

```sh
.venv/bin/python benchmark/ltspice.py --report-only --line-profile benchmark
```

Plotting uses the optional `matplotlib` dependency and occurs outside timing.
Charts keep Julia solve-only, LTspice logged simulation, and LTspice process
wall time separate; reduced-model charts exclude Krylov compilation.

The `strict` line profile uses much tighter local controls and writes a separate
`strict/` result directory:

```sh
.venv/bin/python benchmark/ltspice.py --line-profile strict --repetitions 3
.venv/bin/python -m unittest discover -s benchmark -p 'test_ltspice.py'
```

Each child process has a timeout (`--timeout`, default 120 seconds). Failures,
missing output files, unsupported mappings, incompatible AC grids, out-of-range
interpolation and voltage threshold violations raise errors. Old output files
are removed before each simulation so a failed run cannot validate stale RAW
data. A rerun invalidates that profile's previous summary/report before timing.

## Same physics, not identical numerical algorithms

DC and 81-point biased AC use the five existing RC/RLC, lossy capacitor,
nonlinear capacitor and diode-diffusion fixtures. Transients use the same
cosine source, zero initial capacitor voltage (and RLC inductor current), six
periods, 385 output times, and original maximum internal step limits.
Initial conditions appear only in transient decks: this installed simulator
changed the DC solution when capacitor `IC=0` was also present in an OP deck.
The two Julia realizations of the lossy capacitor share one LTspice circuit;
both Julia timings are retained in `julia_circuits/`, while the summary selects
the fixture's first realization (`compiled_current_law`).

LTspice mappings are:

- Linear capacitor: ordinary C; lossy capacitor: explicit parallel R and C.
- Nonlinear capacitor: charge-defined C, `Q=C*x+alpha*x^3/3`.
- Diode/diffusion: behavioral current `I=Is*(exp(v/VT)-1)` and charge-defined C,
  `Q=C*x+tau*Is*(exp(x/VT)-1)`. A vendor diode model would introduce different
  temperature/junction laws, so it is deliberately not substituted.
- Transmission line: every original series L and shunt C, including half
  endpoint capacitors, original terminations, and the raised-cosine pulse.
  The source is a behavioral voltage source with the exact pulse expression,
  not a sampled PWL approximation or an ideal distributed-line replacement.

All inductors explicitly use `Rser=0`: LTspice's implicit inductor loss would
otherwise change the ladder. Optional capacitance/shunt conductance and the
per-farad capacitor leakage are explicitly zero. Only requested voltages are
saved, with compression disabled and double-precision dependent variables.

Julia BLAS uses one thread. The installed LTspice threading default is left
unchanged: this macOS build rejects `.options numthreads=1`; no equal-thread
claim is made. `.options method=trap` is reported as **modified trap** in the
actual logs. This includes saved-waveform post-processing, unlike Julia's
plain trapezoidal reference. The logged method and step/iteration counters
are retained for each sample.

Circuit jobs use the fixture `reltol` and `atol` as LTspice `reltol`,
`abstol` and `vntol`, but these have different meanings from Julia's scaled
Newton residual controls. LTspice additionally uses `chgtol=1e-18 C` and
`trtol=0.1`. These were tightened after the original defaults produced a
31.6-microvolt RC difference, exceeding the unchanged 20-microvolt threshold.
The source, maximum step and acceptance threshold were not relaxed.

| Line profile | reltol | abstol (A) | vntol (V) | chgtol (C) | trtol |
|---|---:|---:|---:|---:|---:|
| `benchmark` | 1e-3 | 1e-12 | 1e-6 | 1e-16 | 1 |
| `strict` | 1e-6 | 1e-12 | 1e-9 | 1e-18 | 1 |

Both line profiles use the original `2^-36 s` maximum step and the same
acceptance criterion across all three probes and all 4812 saved times:
`1e-6 V + 0.005 * peak(abs(Julia full-order response))`.
The strict profile is a local-accuracy sensitivity control, **not** the
default performance headline. In the initial comparison it needed about
54,000 saved steps versus about 5,250 with the benchmark profile, despite
similar approximately 1.5-mV differences from the finite-step Julia reference.
The Julia Krylov results are retained separately with their compilation times
and errors; LTspice is always solving the unreduced physical ladder.

## Timing and validation

Every job records a first observation, one unreported-in-summary warm-up, and
three warmed samples. These are fresh LTspice processes, not an in-process
cached circuit API. "First observed" does not mean a cold machine or cold disk
cache; earlier smoke tests and other jobs can warm the OS/application caches.

Three distinct scopes matter:

1. **Julia warmed solve:** existing solver timing, excluding compilation,
   package startup, validation and waveform export.
2. **LTspice logged elapsed:** the simulator's own setup/solve/output time,
   reported to millisecond resolution.
3. **LTspice process wall:** direct batch launch through child-process exit,
   including startup/shutdown and output generation.

The LTspice columns are not directly interchangeable with Julia's
solve-only microbenchmark. A zero logged time is below reporting resolution,
not zero computation. Process startup is especially important on small cases.
Allocations in Julia are not comparable to LTspice RAW sizes or resident
memory, so no cross-engine memory-efficiency claim is made.

Every measured output must match Julia: 1e-9 V for DC/AC, 2e-5 V for circuit
TD, and the original line threshold above. The exact logarithmic AC grid is
checked rather than interpolated. TD is interpolated without extrapolation.
The final transient period is also compared against Julia's independently
computed exact linear harmonics or nonlinear HB waveform within 2e-5 V.
LTspice has no corresponding periodic MNA HB operation here; neither FFT nor
transient timing is relabeled as an LTspice harmonic-balance benchmark.

These are results for the listed sources, finite time windows and installed
versions, not a general ranking of circuit simulators.
