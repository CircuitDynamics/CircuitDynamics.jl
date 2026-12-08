# SPICE decks

```@meta
Description = "Run LTspice- and ngspice-style SPICE decks in Julia with run_netlist: supported elements, .model devices, .op/.dc/.ac/.tran, .step, .meas, .save and LTspice .raw files."
```

[`run_netlist`](@ref) reads an LTspice- or ngspice-style deck (a path or the
deck text), executes every analysis directive and returns named results. The
lower-level steps are available separately: [`parse_spice`](@ref) and
[`read_spice`](@ref) read a deck, [`spice_circuit`](@ref) elaborates it into a
flat netlist with bound devices, and [`spice_compile`](@ref) compiles it (a
[`LinearCircuit`](@ref) without devices, a [`CircuitDAE`](@ref) otherwise).

```julia
run = run_netlist("deck.cir")                 # a path, or the deck text itself
tran = run["tran"]                            # analysis result
tran.scale                                    # time points (s)
tran["V(out)"]; tran["I(R1)"]; tran["V(in,out)"]; tran["V(out)/V(in)"]
measurement(run, "trise")                     # .meas value (a vector over .step points)
run["op", 2]                                  # result of .step point 2
write_raw("rc.raw", run, "tran")              # LTspice-readable waveform file
plot = only(read_raw("rc.raw")); plot["V(out)"]
```

Results are named `op`, `dc`, `ac` and `tran` (`tran2`, … for repeated
directives). Vectors are `V(node)` and `I(element)`; element currents flow
from the positive to the negative terminal, and two-terminal device currents
use the device's SPICE name. Any expression of vectors can be read. `.meas`
values that cannot be evaluated (condition never met) are recorded as
failures, and [`measurement`](@ref) raises with the reason.

`run_netlist(deck; parameters=Dict(...), dc=(; ...), tran=(; ...))` overrides
`.param` values and solver keywords; `registry=` supplies a preloaded model
catalog (recommended for repeated runs); `save=` and `optimize=` select and
optimize outputs (see [Model reduction](reduction.md#Output-selection)).

## Syntax

- **Title and comments.** As in SPICE, the first line is the title
  (`parse_spice(text; title=false)` disables this); `.title` overrides it.
  `*` comment lines, inline `;` comments and `+` continuations are accepted.
  Names are case-insensitive; `0` and `gnd` are ground. Everything after
  `.end` is ignored.
- **Numbers.** Scale suffixes `T G MEG K M MIL U N P F` (`1M` is milli, `1F`
  is femto) may be followed by unit letters, which are ignored as in SPICE
  (`5A`, `10pF`, `1kOhm`, `1nH`, `1ns`, `1kHz`). Unrecognized or ambiguous
  letters produce a warning with the interpreted value but keep SPICE's
  meaning: `1aF` is `1.0` (`A` is ampere, not atto) and `1foo` is `1e-15`.
  Write base-SI scientific notation (`1e-18`) when a suffix is ambiguous.
- **Parameters and expressions.** `.param a=1 b={2*a}` (braces optional in
  `.param`, required in element values; `'expr'` quotes are equivalent) and
  `.func name(args) = expr`. Expressions support `+ - * / % ^ **`,
  comparisons, `&& || !`, `?:`, `pi`, and the functions `sin cos tan asin acos
  atan atan2 sinh cosh tanh asinh acosh atanh exp ln log log10 sqrt abs sgn
  floor ceil int round min max pow pwr pwrs limit if u uramp` (plus
  `mag db ph re im conj` in AC measurements). Expressions are interpreted from
  a parsed syntax tree; Julia code is never evaluated.
- **Subcircuits.** `.subckt name pins [params:] a=1 …` / `.ends` and
  `X… name [params:] a=2`. Instance parameters are evaluated in the caller's
  scope and must be declared on the `.subckt` line; `.param`, `.model` and
  `.func` inside a body are local. Internal nodes are named `xinst:node` and
  elements `r:xinst/rname`.
- **Files.** `.include file`, `.lib file` and `.lib file section` … `.endl` are
  expanded relative to the including file.

## Elements and sources

- R, L, C (`m=` multiplier; `ic=` on C and L), independent V and I sources,
  E and G (linear gain; `VALUE={expr}` becomes a behavioral source), F, H,
  K (two or more inductors; more than two couple every pair), X subcircuits,
  ideal lossless transmission lines `T` (see
  [Transient analysis](transient.md#Ideal-transmission-lines)), and the
  devices D, Q, M, J, S, W and B below.
- Source cards: `[DC] v`, `AC mag [phase°]` and one waveform:
  `PULSE(v1 v2 td tr tf pw per)`, `SIN(vo va f td θ φ ncycles)`,
  `EXP(v1 v2 td1 τ1 td2 τ2)`, `PWL(t v …) [td=] [r=]` or `PWL file=name`, and
  `SFFM(vo va fc mdi fs)`. They map to [`PulseSource`](@ref),
  [`SinusoidalSource`](@ref), [`ExpSource`](@ref), [`PWLSource`](@ref) and
  [`SFFMSource`](@ref) (or SPICE-specific variants for ideal steps, delayed
  sines and PWL repeats). Without `DC`, the DC value is the waveform at
  `t = 0`.

## Devices and `.model`

`.model name type(params)` cards bind device lines to catalog models. Model
parameters use lowercase SPICE names; instance parameters are added.

| Line | Terminals | `.model` type → catalog id | Instance parameters |
|---|---|---|---|
| `Dname a k model [area]` | (a, k) | `D` → `spice.diode` | `area` |
| `Qname c b e [s] model [area]` | (c, b, e[, s]) | `NPN`/`PNP` → `spice.npn`/`spice.pnp` | `area` |
| `Mname d g s b model [L= W= M=]` | (d, g, s, b) | `NMOS`/`PMOS` (level 1) → `spice.nmos`/`spice.pmos` | `l`, `w`, `m` |
| `Jname d g s model [area]` | (d, g, s) | `NJF`/`PJF` → `spice.njf`/`spice.pjf` | `area` |
| `Sname p n cp cn model` | (p, n, cp, cn) | `SW(Ron Roff Vt Vh)` → `spice.vswitch` | — |
| `Wname p n Vctrl model` | (p, n, ctl, 0) | `CSW(It Ih Ron Roff)` → `spice.vswitch` with `vt=It`, `vh=Ih` | — |
| `Bname p n V={expr}` / `I={expr}` | (p, n, nodes read by `V()`) | behavioral source | — |

The device models are described in [Devices](devices.md#SPICE-compact-models)
and the switch modes in [Transient analysis](transient.md#Switches). `B`
expressions may read node voltages, branch currents `I(Vname)` and the
simulation time `time`. Temperature coefficients (`XTI`, `EG`, `XTB`, …),
flicker-noise parameters (`KF`, `AF`) and LTspice metadata (`mfg`, `type`,
`Vpk`, …) have no effect at the nominal 27 °C and are dropped; `TNOM ≠ 27` is
rejected. A model id that is not in the registry raises `ArgumentError`.

## Analyses and control directives

| Directive | Behaviour |
|---|---|
| `.op` | operating point ([`solve_dc`](@ref); `.nodeset` guess and `.options` tolerances for decks with devices) |
| `.dc [lin\|dec\|oct] src start stop incr [src2 start2 stop2 incr2]` | source sweeps (first source innermost); the outer source is saved as a vector |
| `.ac dec\|oct\|lin n f1 f2` | small-signal AC about the operating point |
| `.tran tstep tstop [tstart [tmax]] [uic]` | output grid `0:tstep:tstop` (`tstep = 0` means `tstop/1000`), trimmed to `t ≥ tstart`; `tmax` is the maximum step |
| `.ic V(n)=v`, element `ic=` | without `uic`: held during the initial DC solution, as in LTspice; with `uic`: initial storage from `.ic`/`ic=`, others zero |
| `.nodeset V(n)=v` | initial guess of DC solves |
| `.options` | `reltol abstol vntol chgtol trtol`, `gmin`, `itl1`/`itl4` (DC/TD iteration limits), `method=trap\|gear\|euler\|trbdf2`, `maxord`, `maxstep`; `plotwinsize numdgt …` are accepted without effect; other options are rejected |
| `.step [lin\|dec\|oct] param name start stop incr`, `.step param name list …`, `.step Vsrc …` | serial sweep, first `.step` varies fastest |
| `.meas [tran\|ac\|dc\|op] name …` | `FIND … AT=`, `FIND … WHEN`, `WHEN`, `AVG/RMS/PP/MAX/MIN/INTEG … [FROM= TO=]`, `TRIG … TARG …` (or `TRIG AT=`), `PARAM`; `RISE/FALL/CROSS=n\|LAST`, `TD=` |
| `.save`, `.probe`, `.print`, `.plot` | keep only the listed `V()`/`I()` vectors (`all` keeps everything) |
| `.temp 27`, `.backanno`, `.port`, `.end` | accepted; other temperatures are rejected |

**Engines.** Decks without devices run on the exact linear engines; their
transient uses fixed steps on the `.tran` grid, so accuracy is set by `tstep`
and `tmax`. Decks with devices, `.options` tolerances, `method=gear` or
`trbdf2`, or `run_netlist(…; engine=:nonlinear)` use the adaptive engine with
local error control (see [Transient analysis](transient.md#Engines)).
`run_netlist` sets the minimum step to `1e-14·tstop`, as SPICE does; override
it with `tran=(; minstep=...)`.

**Outputs.** Result vectors are computed on demand: currents, and the rates
needed by capacitor and device currents, are computed only for vectors that
are kept, measured or read. A restricting `.save` is passed to the engines,
which then record only the saved currents.

## LTspice `.raw` files

[`write_raw`](@ref)`(path, run, "tran"; format=:binary|:ascii, encoding=:utf16|:ascii)`
writes LTspice-compatible files: a UTF-16LE header (as LTspice writes;
`encoding=:ascii` for ngspice-style headers), real data as Float64 and AC data
as ComplexF64, with `.step` runs concatenated and flagged as stepped.
[`read_raw`](@ref)`(path)` returns the plots of a file and reads LTspice
(compressed Float32 data with a Float64 scale, `double`, `fastaccess`,
complex, ASCII) and ngspice files; [`raw_steps`](@ref) splits stepped data.

## Exporting netlists

[`netlist_text`](@ref)`(netlist)` writes a flat netlist (all element kinds and
waveforms) as SPICE cards, and [`spice_card`](@ref)`(element)` writes one card.

## Limitations

- Nominal temperature (27 °C) only; no temperature sweeps or scaling.
- No `.noise`, `.tf`, `.four`, `.sens` or `.pz` analyses; no POLY, TABLE or
  LAPLACE sources.
- MOSFET level 1 only (no BSIM); the BJT model has no substrate capacitance;
  MOS `CBD`/`CBS` are constant; device noise is not modeled.
- LTspice instance parasitics (`Rser`, `Rpar`, `Cpar`, `Lser`) are not read;
  model them as explicit elements. LTspice's default inductor includes a
  series and a parallel resistance, which explains small differences on
  inductive circuits (see [Comparison with LTspice](benchmarks.md#Model-agreement)).
- A capacitor–source loop whose charge-form stepping matrix is singular raises
  `CircuitSolveError`.
- `.step` runs serially. For threaded parameter studies call `run_netlist`
  with `parameters=Dict(...)` inside [`sweep`](@ref).
