# Tutorials

```@meta
Description = "Executed Julia circuit simulation tutorials: RC SPICE analyses, ForwardDiff LC tuning, diode harmonic balance, custom devices, constitutive models and cryogenic noise."
```

Every Julia block on the tutorial pages is executed when the documentation is
built, and each tutorial loads its own dependencies, so the pages can be read
independently.

| Tutorial | Shows |
|---|---|
| [RC low-pass: DC, AC and transient](examples/rc-lowpass.md) | one SPICE deck through three analyses; the −3 dB corner |
| [LC tuning with forward-mode AD](examples/lc-forward-ad.md) | differentiating through the AC solver with ForwardDiff to tune a resonator to 600 MHz |
| [Diode harmonic balance](examples/diode-harmonic-balance.md) | a SPICE diode pumped at 1 MHz; harmonic spectrum |
| [A custom stateful device](examples/custom-device.md) | an `@device` model with an internal state in a circuit |
| [Authoring a constitutive model](examples/constitutive-model.md) | a nonlinear capacitor from a current–charge law, registered as a versioned model and run in DC, AC, TD and HB |
| [Cryogenic thermal noise](examples/cryogenic-noise.md) | Callen–Welton noise of a matched attenuator at 20 mK |
| [Validation studies](examples/validation-studies.md) | resonators, an LC ladder against the telegrapher equations, and catalog models against analytic references |

## Example scripts

Longer standalone scripts are in the repository's `examples/` folder and run
with `julia --project=. examples/<name>.jl`. The test suite runs each of them
at reduced size.

| Script | Shows |
|---|---|
| `cmos_ring_oscillator.jl` | SPICE deck with MOS devices, `.ic` start, adaptive transient, `.meas` |
| `bjt_amplifier.jl` | BJT `.op` and `.ac`; gain against a small-signal hand estimate |
| `diode_mixer_hb.jl` | multi-tone HB with an S-parameter filter block and a vector-fitted block |
| `prima_rc_mesh.jl` | PRIMA reduction of an RC mesh: AC and transient accuracy and speed |
| `memristor_device.jl` | `@device` with an internal state against an independent RK4 reference |
| `threaded_sweep.jl` | `sweep(...; threads=true)` over `run_netlist` decks |
| `vector_fit_touchstone.jl` | Touchstone file to passive rational model, with a hold-out check |
| `first_solve_latency.jl` | first-result latency in a fresh process |
| `cryogenic_noise.jl` | symmetrized thermal noise, an imperfect circulator and a mixed-temperature noise budget |
| `experiments/lc_forward_ad.jl` | the LC tuning tutorial with convergence and response plots |
