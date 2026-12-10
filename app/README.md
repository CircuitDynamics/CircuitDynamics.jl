# circuitdynamics-sim: command-line simulation and cold-start options

`app/circuitdynamics-sim.jl` simulates a netlist file from the shell:

```sh
julia --startup-file=no --project=. app/circuitdynamics-sim.jl circuit.cir            # DC operating point
julia --startup-file=no --project=. app/circuitdynamics-sim.jl circuit.cir --tran=1e-6,1001
julia --startup-file=no --project=. app/circuitdynamics-sim.jl circuit.cir --ac=1e3,1e9,201 --output=ac.csv
```

Without `--tran` or `--ac`, `circuitdynamics-sim circuit.cir` executes the
deck's own directives (`.op`, `.dc`, `.ac`, `.tran`, `.step`, …) through
`run_netlist`; `--tran` and `--ac` run the explicit linear analyses shown
above. `--time` reports the simulation wall time after loading on stderr. Exit
status: 0 success, 1 usage error, 2 simulation error.

## Cold start

`CircuitDynamics` ships a PrecompileTools workload (`src/core/precompile.jl`), so a fresh
process loads in about 1.4 s (`app/latency_using.jl` breaks it down) and the first DC/AC/TD/HB solve of a small circuit
takes milliseconds (`julia --project=. app/latency.jl` measures both). SPICE
decks are covered by a second workload of representative decks
(`src/core/precompile_decks.jl`, one deck per common device-model variant);
`julia --project=. app/latency_decks.jl` times the first and second
`run_netlist` of the LTspice benchmark decks in a fresh process. The measured
figures are in [`docs/benchmarks/ltspice-parity.md`](../docs/benchmarks/ltspice-parity.md)
(cold-start table) and summarized on the
[Performance](https://circuitdynamics.github.io/CircuitDynamics.jl/dev/performance/)
page of the manual. For LTspice-like start-up of a command-line tool, compile the package and the
CLI into a custom system image with
[PackageCompiler.jl](https://github.com/JuliaLang/PackageCompiler.jl):

```sh
julia --startup-file=no app/build_sysimage.jl          # writes app/build/circuitdynamics.<dylib|so|dll>
julia -J app/build/circuitdynamics.dylib --startup-file=no --project=. app/circuitdynamics-sim.jl circuit.cir --time
```

PackageCompiler is **not** a dependency of CircuitDynamics: the build script
installs it into a separate shared environment (`@circuitdynamics-build`;
`--env=NAME` selects another) and builds the image for this checkout. The image
contains the package workloads, the representative SPICE decks run through the
CLI (`app/precompile_app.jl`) and the CLI's own functions. `--output=FILE` sets
the image path and `--cpu-target=generic` builds an image for other machines of
the same architecture (the default, `native`, targets the build machine). The
build takes several minutes.

With the image, `using CircuitDynamics` takes negligible time and the first
solve runs native code compiled into the image: the first result of a small
deck arrives 0.25–0.35 s after the process starts (1.5–1.7 s without it, Apple
M1). Use the image's extension (`.so` on Linux, `.dll` on Windows) in the `-J`
path. Rebuild the image after
updating CircuitDynamics, its dependencies or the CLI; a stale image runs the
old code without warning. `julia app/latency_cold.jl [--sysimage=FILE]`
measures the time from process start to the first result of the parity
suite's small decks in fresh processes, with or without an image. A
relocatable executable (`create_app`) additionally needs a small wrapper
package defining `julia_main()::Cint` that calls `main(ARGS)` from
`circuitdynamics-sim.jl`; the system-image route above avoids that.
