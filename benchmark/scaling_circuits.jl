"""
Parameterized circuit-scaling generators.

Every generator returns a `ScalingCircuit` holding the linear `Netlist`, the
catalog nonlinear devices to attach (if any), a stimulus and a probe node.
`ltspice_netlist(circuit; analysis)` emits an equivalent LTspice-compatible
`.cir` deck (R/L/C/V/I/D, `.model D`, `.tran`/`.ac`/`.op`) for the
LTspice comparison harness. Unknown counts grow linearly with the size argument.
"""
module ScalingCircuits

using CircuitDynamics
using Printf

export ScalingCircuit, rc_ladder, rlc_line, diode_ladder, diode_bridge,
    nonlinear_capacitor_ladder, rc_mesh, diode_mesh, resonator_chain, scaling_generators,
    ltspice_netlist, model_assembly, compile_scaling, stimulus

"""Catalog device instance: `id`, instance `name`, terminals and parameters."""
struct ScalingDevice
    id::String
    name::String
    positive::String
    negative::String
    parameters::Dict{String,Float64}
end

"""
`netlist` is linear; `devices` are nonlinear catalog branches. `source` names the
driving independent source, driven in TD by `offset + amplitude*cos(2πf t)`.
"""
struct ScalingCircuit
    name::String
    size::Int
    netlist::Netlist
    devices::Vector{ScalingDevice}
    source::String
    amplitude::Float64
    offset::Float64
    frequency::Float64
    tstop::Float64
    tstep::Float64
    fstart::Float64
    fstop::Float64
    probe::String
end

stimulus(c::ScalingCircuit) =
    Dict(c.source => SinusoidalSource(c.amplitude, c.frequency; offset=c.offset))

element(name, kind, p, n; kwargs...) = NetlistElement(name, kind, p, n; kwargs...)

"""RC ladder: `n` series 10 Ω / shunt 1 nF sections (n+2 unknowns)."""
function rc_ladder(n::Integer; r=10.0, c=1e-9)
    els = [element("V1", :V, "n0", "0"; dc=1.0, ac=1.0)]
    for k in 1:n
        push!(els, element("R$k", :R, "n$(k-1)", "n$k"; value=r))
        push!(els, element("C$k", :C, "n$k", "0"; value=c))
    end
    return ScalingCircuit("rc_ladder", n, Netlist(els; title="rc_ladder_$n"), ScalingDevice[],
        "v1", 0.5, 0.5, 1e7, 1e-6, 1e-9, 1e3, 1e8, "n$n")
end

"""Lumped 50 Ω transmission line: series L, shunt C, matched source and load (2n+3 unknowns)."""
function rlc_line(n::Integer; l=2.5e-10, c=1e-13)
    els = [element("V1", :V, "in", "0"; dc=0.0, ac=1.0), element("RS", :R, "in", "n0"; value=50.0)]
    for k in 1:n
        push!(els, element("L$k", :L, "n$(k-1)", "n$k"; value=l))
        push!(els, element("C$k", :C, "n$k", "0"; value=c))
    end
    push!(els, element("RL", :R, "n$n", "0"; value=50.0))
    delay = n * sqrt(l * c)
    return ScalingCircuit("rlc_line", n, Netlist(els; title="rlc_line_$n"), ScalingDevice[],
        "v1", 1.0, 0.0, 1 / (20 * sqrt(l * c)), 2delay, delay / max(n, 100), 1e6, 0.5 / sqrt(l * c), "n$n")
end

diode(name, p, n) = ScalingDevice("nonlinear.diode", name, p, n,
    Dict("saturation_current" => 1e-14, "thermal_voltage" => 0.02585, "ideality" => 1.0,
         "capacitance" => 1e-12, "transit_time" => 0.0))

"""RC ladder with a Shockley diode from every node to ground."""
function diode_ladder(n::Integer)
    base = rc_ladder(n)
    devices = [diode("xd$k", "n$k", "0") for k in 1:n]
    return ScalingCircuit("diode_ladder", n, base.netlist, devices, "v1", 0.2, 0.5, 1e7,
        1e-7, 1e-9, 1e3, 1e8, "n$n")
end

"""`n` full-wave bridge cells on one sinusoidal source, each with an RC load and 1 MΩ bleeders."""
function diode_bridge(n::Integer)
    els = [element("V1", :V, "a", "0"; dc=0.0, ac=1.0)]
    devices = ScalingDevice[]
    for k in 1:n
        push!(els, element("RS$k", :R, "a", "x$k"; value=1.0))
        push!(els, element("RL$k", :R, "p$k", "m$k"; value=1e3))
        push!(els, element("CL$k", :C, "p$k", "m$k"; value=1e-7))
        # Bleeders give every cell a DC path to ground at zero bias.
        push!(els, element("RP$k", :R, "p$k", "0"; value=1e6))
        push!(els, element("RM$k", :R, "m$k", "0"; value=1e6))
        append!(devices, [diode("xa$k", "x$k", "p$k"), diode("xb$k", "0", "p$k"),
            diode("xc$k", "m$k", "x$k"), diode("xd$k", "m$k", "0")])
    end
    return ScalingCircuit("diode_bridge", n, Netlist(els; title="diode_bridge_$n"), devices,
        "v1", 5.0, 0.0, 1e5, 2e-5, 1e-7, 1e3, 1e8, "p1")
end

"""RC ladder with cubic nonlinear charge `q=C v + α v^3/3` to ground."""
function nonlinear_capacitor_ladder(n::Integer; c=1e-9, alpha=2e-10)
    els = [element("V1", :V, "n0", "0"; dc=0.0, ac=1.0)]
    devices = ScalingDevice[]
    for k in 1:n
        push!(els, element("R$k", :R, "n$(k-1)", "n$k"; value=10.0))
        push!(devices, ScalingDevice("nonlinear.capacitor", "xc$k", "n$k", "0",
            Dict("capacitance" => c, "cubic" => alpha)))
    end
    return ScalingCircuit("nonlinear_capacitor_ladder", n,
        Netlist(els; title="nonlinear_capacitor_ladder_$n"), devices, "v1", 1.0, 0.0, 1e7,
        1e-7, 1e-9, 1e3, 1e8, "n$n")
end

"""`side`×`side` resistive power grid, decoupling C per node, corner supply and ≤16 load currents."""
function rc_mesh(side::Integer; r=0.1, c=1e-12)
    node(i, j) = "g$(i)_$(j)"
    els = [element("V1", :V, "vdd", "0"; dc=1.0, ac=1.0), element("RS", :R, "vdd", node(1, 1); value=0.01)]
    for i in 1:side, j in 1:side
        i < side && push!(els, element("RX$(i)_$(j)", :R, node(i, j), node(i + 1, j); value=r))
        j < side && push!(els, element("RY$(i)_$(j)", :R, node(i, j), node(i, j + 1); value=r))
        push!(els, element("C$(i)_$(j)", :C, node(i, j), "0"; value=c))
    end
    # A fixed 4x4 grid of load currents (source stamps are dense per source).
    loads = unique(clamp.(round.(Int, side .* (1:4) ./ 5), 1, side))
    for i in loads, j in loads
        push!(els, element("I$(i)_$(j)", :I, node(i, j), "0"; dc=1e-4))
    end
    return ScalingCircuit("rc_mesh", side, Netlist(els; title="rc_mesh_$side"), ScalingDevice[],
        "v1", 0.05, 1.0, 1e8, 1e-8, 1e-11, 1e3, 1e10, node(side, side))
end

"""`rc_mesh(side)` with a Shockley diode from every grid node to ground, biased near turn-on."""
function diode_mesh(side::Integer)
    base = rc_mesh(side)
    devices = [diode("xd$(i)_$(j)", "g$(i)_$(j)", "0") for i in 1:side for j in 1:side]
    return ScalingCircuit("diode_mesh", side, base.netlist, devices, "v1", 0.1, 0.6, 1e8,
        2e-8, 1e-11, 1e3, 1e10, base.probe)
end

"""Chain of `n` parallel LC resonators to ground coupled by series capacitors."""
function resonator_chain(n::Integer; l=1e-9, c=1e-12, cc=1e-13)
    els = [element("V1", :V, "in", "0"; dc=0.0, ac=1.0), element("RS", :R, "in", "r1"; value=50.0)]
    for k in 1:n
        push!(els, element("L$k", :L, "r$k", "0"; value=l))
        push!(els, element("C$k", :C, "r$k", "0"; value=c))
        push!(els, element("RQ$k", :R, "r$k", "0"; value=1e4))
        k < n && push!(els, element("CC$k", :C, "r$k", "r$(k+1)"; value=cc))
    end
    push!(els, element("RL", :R, "r$n", "0"; value=50.0))
    fr = 1 / (2pi * sqrt(l * c))
    return ScalingCircuit("resonator_chain", n, Netlist(els; title="resonator_chain_$n"),
        ScalingDevice[], "v1", 1.0, 0.0, fr, 50 / fr, 1 / (40 * fr), fr / 2, 2 * fr, "r$n")
end

"""Name => generator. Size arguments map to roughly linear unknown counts."""
scaling_generators() = Dict(
    "rc_ladder" => rc_ladder, "rlc_line" => rlc_line, "diode_ladder" => diode_ladder,
    "diode_bridge" => diode_bridge, "nonlinear_capacitor_ladder" => nonlinear_capacitor_ladder,
    "rc_mesh" => rc_mesh, "resonator_chain" => resonator_chain, "diode_mesh" => diode_mesh)

"""`ModelAssembly` with the nonlinear devices attached from the model catalog."""
function model_assembly(c::ScalingCircuit; registry=load_model_catalog())
    instances = [instantiate_model(registry, d.id, d.name; parameters=d.parameters,
                     ports=Dict("branch" => (d.positive, d.negative))) for d in c.devices]
    return ModelAssembly(registry, c.netlist; instances)
end

"""Compiled circuit: `LinearCircuit` without devices, otherwise `CompiledNonlinearCircuit`."""
compile_scaling(c::ScalingCircuit) =
    isempty(c.devices) ? compile_netlist(c.netlist) : compile_models(model_assembly(c))

spice(x::Real) = @sprintf("%.12g", x)

function source_card(c::ScalingCircuit, e::NetlistElement, analysis)
    card = "$(uppercase(e.name)) $(e.positive) $(e.negative)"
    if e.name == c.source && analysis == :tran
        return card * " SIN($(spice(c.offset)) $(spice(c.amplitude)) $(spice(c.frequency)) 0 0 90)"
    end
    card *= " DC $(spice(e.dc))"
    analysis == :ac && e.ac != 0 && (card *= " AC $(spice(abs(e.ac))) $(spice(rad2deg(angle(e.ac))))")
    return card
end

"""
LTspice-compatible deck for one analysis (`:tran`, `:ac` with 100 points, or
`:op`). Catalog diodes become `D` cards on `.model` lines with matching IS, N,
constant junction capacitance (`CJO`, `M=0`) and TT; nonlinear capacitors become
charge-defined `C ... Q=` cards. Element and node names are unchanged.
"""
function ltspice_netlist(c::ScalingCircuit; analysis::Symbol=:tran)
    analysis in (:tran, :ac, :op) || throw(ArgumentError("analysis must be :tran, :ac or :op"))
    lines = ["* $(c.netlist.title) (CircuitDynamics scaling benchmark)"]
    for e in c.netlist.elements
        name = uppercase(e.name)
        if e.kind in (:R, :L, :C)
            push!(lines, "$name $(e.positive) $(e.negative) $(spice(e.value))")
        else
            push!(lines, source_card(c, e, analysis))
        end
    end
    models = Dict{String,String}()
    for d in c.devices
        p = d.parameters
        if d.id == "nonlinear.diode"
            key = "D" * string(hash(sort!(collect(p))) % 100000)
            models[key] = ".model $key D(IS=$(spice(p["saturation_current"])) " *
                "N=$(spice(p["ideality"] * p["thermal_voltage"] / 0.02585)) " *
                "CJO=$(spice(p["capacitance"])) M=0 TT=$(spice(p["transit_time"])))"
            push!(lines, "D$(uppercase(d.name)) $(d.positive) $(d.negative) $key")
        elseif d.id == "nonlinear.capacitor"
            push!(lines, "C$(uppercase(d.name)) $(d.positive) $(d.negative) " *
                "Q=$(spice(p["capacitance"]))*x+$(spice(p["cubic"]))*x**3/3")
        else
            throw(ArgumentError("no LTspice translation for $(d.id)"))
        end
    end
    append!(lines, sort!(collect(values(models))))
    if analysis == :tran
        push!(lines, ".tran 0 $(spice(c.tstop)) 0 $(spice(c.tstep))")
    elseif analysis == :ac
        push!(lines, ".ac lin 100 $(spice(c.fstart)) $(spice(c.fstop))")
    else
        push!(lines, ".op")
    end
    push!(lines, ".save V($(c.probe))", ".end")
    return join(lines, "\n") * "\n"
end

end
