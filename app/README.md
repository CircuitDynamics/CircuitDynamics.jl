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
process loads in about 1.5 s (`app/latency_using.jl` breaks it down) and the first DC/AC/TD/HB solve of a small circuit
takes milliseconds (`julia --project=. app/latency.jl` measures both). SPICE
decks are covered by a second workload of representative decks
(`src/core/precompile_decks.jl`, one deck per common device-model variant);
`julia --project=. app/latency_decks.jl` times the first and second
`run_netlist` of the LTspice benchmark decks in a fresh process. The measured
figures are in [`docs/benchmarks/ltspice-parity.md`](../docs/benchmarks/ltspice-parity.md)
(cold-start table) and summarized on the
[Performance](https://www.itstorque.com/CircuitDynamics.jl/stable/performance/)
page of the manual. For LTspice-like start-up of a command-line tool,
bake the package and the CLI into a custom sysimage with
[PackageCompiler.jl](https://github.com/JuliaLang/PackageCompiler.jl).
PackageCompiler is **not** a dependency of CircuitDynamics; install it in a separate
environment:

```sh
julia -e 'using Pkg; Pkg.activate("circuitdynamics-build"; shared=true); Pkg.add("PackageCompiler")'
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. -e '
    push!(LOAD_PATH, "@circuitdynamics-build")
    using PackageCompiler
    create_sysimage(["CircuitDynamics"]; sysimage_path="circuitdynamics-sim.so",
        precompile_execution_file="app/precompile_app.jl")'
```

(On macOS and Windows the conventional extensions are `.dylib` and `.dll`.) Then run the CLI with the sysimage:

```sh
julia -J circuitdynamics-sim.so --startup-file=no --project=. app/circuitdynamics-sim.jl circuit.cir --time
```

`using CircuitDynamics` then takes negligible time and the first solve runs
native code compiled into the image. Rebuild the system image after updating
CircuitDynamics; a stale image runs the old code without warning. A relocatable executable (`create_app`)
additionally needs a small wrapper package defining `julia_main()::Cint` that
calls `main(ARGS)` from `circuitdynamics-sim.jl`; the sysimage route above avoids that.
