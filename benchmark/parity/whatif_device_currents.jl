# What-if measurement (docs/benchmarks/ltspice-parity.md): the TD
# post-processing of N-terminal device currents (`_nl_device_currents!`,
# src/analysis/transient/nonlinear.jl) dominates warm `run_netlist` on device
# decks. This script times the parity decks with the current implementation
# and with a type-stable replacement (function barrier per device, static
# arrays, no per-sample allocation), and checks the currents agree.
# The replacement is applied in this process only; no package file changes.
#
#   OPENBLAS_NUM_THREADS=1 julia --startup-file=no --project=. benchmark/parity/whatif_device_currents.jl
using CircuitDynamics
using StaticArrays: SVector
using Printf
using TOML

include(joinpath(@__DIR__, "decks.jl"))
using .ParityDecks

const NAMES = ["diode_bridge", "bjt_ce_tran", "cmos_ring_5", "cmos_ring_21", "cmos_chain_10", "cmos_chain_100",
    "opamp_filter", "transformer_rect", "diode_clipper_b", "diode_clipper_btime", "buck_smooth", "buck_hard"]

"""Verbatim copy of the current implementation (src/analysis/transient/nonlinear.jl)."""
function original_device_currents!(currents, c, state, derivative, events=nothing, times=nothing)
    CircuitDynamics._nl_has_terminal_devices(c) || return currents
    for b in c.devices
        m = b.instance.implementation
        d = events === nothing ? nothing : findfirst(==(b.instance.name), events.names)
        nt = length(m.terminals)
        out = [zeros(size(state, 2)) for _ in 1:nt]
        y, ydot = zeros(length(b.cols)), zeros(length(b.cols))
        for k in axes(state, 2)
            d === nothing || CircuitDynamics.event_state!(events.devices[d],
                events.states[d][searchsortedfirst(events.state_times[d], times[k])])
            for (i, j) in enumerate(b.cols)
                y[i] = j == 0 ? 0.0 : state[j, k]
                ydot[i] = j == 0 || derivative === nothing ? 0.0 : derivative[j, k]
            end
            v = device_values(m, y)
            current = v.f .+ v.dq * ydot
            for t in 1:nt
                out[t][k] = current[t]
            end
        end
        for (t, terminal) in enumerate(m.terminals)
            currents["$(b.instance.name).$(terminal)"] = out[t]
        end
    end
    return currents
end

"""Proposed replacement (same results; validated currents)."""
function fast_device_currents!(currents, c, state, derivative, events=nothing, times=nothing)
    CircuitDynamics._nl_has_terminal_devices(c) || return currents
    for b in c.devices
        d = events === nothing ? nothing : findfirst(==(b.instance.name), events.names)
        _block_currents!(currents, b.instance.name, b.instance.implementation, b.cols, state, derivative,
            d === nothing ? nothing : (events.devices[d], events.states[d], events.state_times[d]), times)
    end
    return currents
end

# Function barrier: the loop is compiled per concrete device type.
function _block_currents!(currents, name, m::CircuitDynamics.TerminalDevice{N,S,L}, cols, state, derivative,
        ev, times) where {N,S,L}
    nt = length(m.terminals)
    ns = size(state, 2)
    out = [Vector{Float64}(undef, ns) for _ in 1:nt]
    for k in 1:ns
        ev === nothing || CircuitDynamics.event_state!(ev[1], ev[2][searchsortedfirst(ev[3], times[k])])
        y = SVector{L,Float64}(ntuple(i -> (j = cols[i]; j == 0 ? 0.0 : state[j, k]), Val(L)))
        ydot = SVector{L,Float64}(ntuple(i -> (j = cols[i]; j == 0 || derivative === nothing ? 0.0 : derivative[j, k]), Val(L)))
        _, f, dq, _ = CircuitDynamics._terminal_jacobian(m, y)
        current = f + dq * ydot
        all(isfinite, current) ||
            throw(DomainError(y, "device $(m.name) returned nonfinite currents"))
        for t in 1:nt
            out[t][k] = current[t]
        end
    end
    for (t, terminal) in enumerate(m.terminals)
        currents["$(name).$(terminal)"] = out[t]
    end
    return currents
end

best(f; reps=5) = (f(); minimum(@elapsed(f()) for _ in 1:reps))

function main()
    rows = []
    for name in NAMES
        deck = case_deck(only(select_cases([name])))
        @eval CircuitDynamics _nl_device_currents!(currents, c, state, derivative, events=nothing, times=nothing) =
            $original_device_currents!(currents, c, state, derivative, events, times)
        # invokelatest: the redefinition is newer than this function's world age.
        base = Base.invokelatest(run_netlist, deck)
        t0 = best(() -> Base.invokelatest(run_netlist, deck))
        @eval CircuitDynamics _nl_device_currents!(currents, c, state, derivative, events=nothing, times=nothing) =
            $fast_device_currents!(currents, c, state, derivative, events, times)
        fast = Base.invokelatest(run_netlist, deck)
        t1 = best(() -> Base.invokelatest(run_netlist, deck))
        a, b = base["tran"].solution.currents, fast["tran"].solution.currents
        keys(a) == keys(b) || error("current sets differ")
        dev = maximum(k -> maximum(abs.(a[k] .- b[k])) / max(maximum(abs, a[k]), 1e-30), collect(keys(a)))
        state_equal = base["tran"].solution.state == fast["tran"].solution.state
        @printf("%-17s current %8.2f ms → proposed %8.2f ms  (%.1f×)  max rel. current difference %.1e, states identical: %s\n",
            name, 1e3t0, 1e3t1, t0 / t1, dev, state_equal)
        push!(rows, (name, t0, t1))
    end
    # Markdown table for docs/benchmarks/ltspice-parity.md; LTspice's median log time from
    # the parity runs (benchmark/parity/run.jl) when present.
    io = IOBuffer()
    println(io, "| Deck | current (ms) | proposed (ms) | speed-up | LTspice log (ms) |\n|---|---:|---:|---:|---:|")
    for (name, t0, t1) in rows
        ltf = joinpath(@__DIR__, "..", "results", "parity", "runs", name, "lt.toml")
        lt = isfile(ltf) ? get(TOML.parsefile(ltf), "log", NaN) : NaN
        @printf(io, "| %s | %.2f | %.2f | %.1f× | %s |\n", name, 1e3t0, 1e3t1, t0 / t1,
            isfinite(lt) ? @sprintf("%.0f", 1e3lt) : "—")
    end
    table = String(take!(io))
    print("\n", table)
    out = joinpath(@__DIR__, "..", "results", "parity", "whatif.md")
    mkpath(dirname(out))
    write(out, table)
end

main()
