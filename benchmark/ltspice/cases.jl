module LTspiceBenchmarkCases

using CircuitDynamics

if !isdefined(parentmodule(@__MODULE__), :CircuitBenchmarkFixtures)
    Base.include(parentmodule(@__MODULE__), joinpath(@__DIR__, "..", "circuit_fixtures.jl"))
end
using ..CircuitBenchmarkFixtures: circuit_fixtures
if !isdefined(parentmodule(@__MODULE__), :LTspiceScalarReferences)
    Base.include(parentmodule(@__MODULE__),joinpath(@__DIR__,"scalar_reference.jl"))
end
using ..LTspiceScalarReferences: converged_scalar_reference

export BenchmarkCase, benchmark_cases, register_case!, case_metadata, build_case

"""
    BenchmarkCase(name, cir::String, build::Function, probes, analyses, tolerances;
                  metadata=Dict(), reference=nothing, independent_reference=nothing)

Stable six-argument interface for independently authored generators. `cir` is
the physical LTspice body, without a title, analysis cards or `.end`. `build()`
returns a public compiled circuit, or `(circuit=..., waveforms=..., initial=...)`.
Probes are bare node names and analyses are `dc`, `ac`, `td`. Optional metadata
declares common grids, source/initial conventions, controls and estimated cost.
`reference(analysis, grid)` optionally returns a probe-by-grid analytic matrix,
or `nothing` for an analysis without an independent analytic solution.
`independent_reference(analysis, grid, tolerances)` optionally returns a
discretized coarse/fine pair with its method, maximum steps, and settings.
Registration never calls the builder or solver.
"""
struct BenchmarkCase
    name::String
    cir::String
    build::Function
    probes::Vector{String}
    analyses::Vector{Symbol}
    tolerances::Dict{String,Any}
    metadata::Dict{String,Any}
    reference::Union{Nothing,Function}
    independent_reference::Union{Nothing,Function}
    function BenchmarkCase(name, cir::String, build::Function, probes, analyses,
            tolerances; metadata=Dict(), reference=nothing, independent_reference=nothing)
        name = String(name)
        isempty(name) && throw(ArgumentError("case name cannot be empty"))
        nodes = String.(collect(probes))
        isempty(nodes) && throw(ArgumentError("provide at least one probe"))
        allunique(nodes) || throw(ArgumentError("duplicate probes"))
        all(n -> occursin(r"^[A-Za-z0-9_.:+-]+$", n), nodes) ||
            throw(ArgumentError("probes must be bare node names, not expressions"))
        kinds = Symbol.(collect(analyses))
        !isempty(kinds) && allunique(kinds) && all(in((:dc, :ac, :td)), kinds) ||
            throw(ArgumentError("analyses must be unique dc/ac/td entries"))
        any(line -> occursin(r"(?i)^\s*\.(end|op|dc|ac|tran|save|options)\b", line),
            split(cir, '\n')) && throw(ArgumentError("cir must contain only physical circuit cards"))
        new(name, cir, build, nodes, kinds,
            Dict{String,Any}(string(k) => v for (k,v) in pairs(tolerances)),
            Dict{String,Any}(string(k) => v for (k,v) in pairs(metadata)), reference,
            independent_reference)
    end
end

function register_case!(registry::AbstractDict, case::BenchmarkCase)
    haskey(registry, case.name) && throw(ArgumentError("duplicate case $(case.name)"))
    registry[case.name] = case
    return case
end

function common_metadata(; f0=1000.0, stop=6/f0, unknowns=0, nonlinear=false,
        initial=Dict{String,Float64}(), sources=Dict(), family="plugin", size=0)
    frequencies = f0 .* 10.0 .^ collect(range(-1, 1; length=41))
    return Dict{String,Any}(
        "cir_has_title"=>false, "frequency_hz"=>frequencies,
        "ac_sweep"=>Dict("kind"=>"dec", "points_per_decade"=>20,
            "start_hz"=>first(frequencies), "stop_hz"=>last(frequencies)),
        "time_s"=>collect(range(0, stop; length=193)),
        "controls"=>Dict("maxstep"=>1/(128*f0), "reltol"=>1e-8, "atol"=>1e-10,
            "reference_maxstep"=>1/(2048*f0), "reference_reltol"=>1e-9,
            "reference_atol"=>1e-11),
        "initial"=>Dict("convention"=>"zero_storage", "uic"=>true, "storage"=>initial),
        "initial_conditions"=>copy(initial),
        "uic"=>true, "sources"=>sources,
        "source_convention"=>"AC peak phasor; TD cosine peak, SINE phase 90 degrees",
        "candidate_strategy"=>nonlinear ? Dict{String,String}() :
            Dict("dc"=>"direct","ac"=>"direct"),
        "estimated_unknowns"=>unknowns, "nonlinear"=>nonlinear,
        "family"=>family, "size"=>size, "default"=>family!="plugin" && size==0,
        "large"=>size>0)
end

function case_metadata(case::BenchmarkCase)
    metadata = merge(common_metadata(), deepcopy(case.metadata))
    grid = Float64.(metadata["time_s"])
    2 <= length(grid) <= 200 && first(grid) == 0 && all(isfinite, grid) &&
        all(>(0), diff(grid)) || throw(ArgumentError("time_s must be an increasing grid from 0 with 2–200 points"))
    frequencies = Float64.(metadata["frequency_hz"])
    !isempty(frequencies) && all(isfinite, frequencies) && all(>(0), frequencies) &&
        all(>(0), diff(frequencies)) || throw(ArgumentError("frequency_hz must be positive and increasing"))
    tolerances = copy(case.tolerances)
    get!(tolerances,"error_atol",1e-9)
    get!(tolerances,"error_reltol",1e-6)
    merge!(metadata, Dict("name"=>case.name, "cir"=>case.cir,
        "probes"=>case.probes, "analyses"=>string.(case.analyses),
        "tolerances"=>tolerances))
    return metadata
end

function build_case(case::BenchmarkCase)
    built = case.build()
    metadata = case_metadata(case)
    if built isa NamedTuple
        hasproperty(built, :circuit) || throw(ArgumentError("builder tuple needs a circuit field"))
        return (; circuit=built.circuit,
            waveforms=get(built, :waveforms, Dict()),
            initial=get(built, :initial, metadata["initial"]["storage"]))
    end
    return (; circuit=built, waveforms=Dict(), initial=metadata["initial"]["storage"])
end

sinusoid_metadata(p) = Dict("v1"=>Dict("kind"=>"sinusoid", "dc"=>p.bias,
    "ac_peak"=>p.amplitude, "offset"=>p.bias, "amplitude"=>p.amplitude,
    "frequency_hz"=>p.f0, "phase_rad"=>0.0))
sinusoid_card(p) =
    "V1 s 0 DC $(p.bias) AC $(p.amplitude) SINE($(p.bias) $(p.amplitude) $(p.f0) 0 0 90)"

function small_body(name, p)
    lines = [sinusoid_card(p)]
    if p.inductance > 0
        append!(lines, ["R1 s b $(p.resistance)", "L1 b a $(p.inductance) Rser=0 IC=0"])
    else
        push!(lines, "R1 s a $(p.resistance)")
    end
    if name in ("native_rc", "native_rlc", "lossy_capacitor")
        push!(lines, "C1 a 0 $(p.capacitance) IC=0")
        p.conductance > 0 && push!(lines, "Rleak a 0 $(1/p.conductance)")
    elseif name == "nonlinear_capacitor"
        push!(lines, "C1 a 0 Q=($(p.capacitance)*x+$(p.cubic)*x**3/3) IC=0")
    elseif name == "diode_diffusion"
        push!(lines, "Bdiode a 0 I=($(p.saturation_current)*(exp(V(a)/$(p.thermal_voltage))-1))")
        push!(lines, "C1 a 0 Q=($(p.capacitance)*x+$(p.transit_time)*$(p.saturation_current)*(exp(x/$(p.thermal_voltage))-1)) IC=0")
    end
    return join(lines, '\n') * "\n"
end

function small_reference(name, p, analysis, grid)
    dc = p.bias/(1+p.resistance*p.conductance)
    if name == "diode_diffusion"
        low, high = 0.0, p.bias
        for _ in 1:80
            v = (low+high)/2
            if v+p.resistance*p.saturation_current*expm1(v/p.thermal_voltage) > p.bias
                high = v
            else
                low = v
            end
        end
        dc = (low+high)/2
    end
    analysis == :dc && return reshape([dc], 1, 1)
    if analysis == :ac
        if name == "diode_diffusion"
            g = p.saturation_current/p.thermal_voltage*exp(dc/p.thermal_voltage)
            values = p.amplitude ./ (1+p.resistance*g .+
                2pi*im .* grid .* p.resistance .* (p.capacitance+p.transit_time*g))
        elseif name == "nonlinear_capacitor"
            values = p.amplitude ./ (1 .+ 2pi*im .* grid .* p.resistance .*
                (p.capacitance+p.cubic*dc^2))
        else
            w = 2pi .* grid
            values = p.amplitude ./ (1+p.resistance*p.conductance .-
                p.inductance*p.capacitance .* w.^2 .+ im .* w .* p.resistance*p.capacitance)
        end
        return reshape(values, 1, :)
    end
    name in ("nonlinear_capacitor", "diode_diffusion") && return nothing
    w = 2pi*p.f0
    H = inv(1+p.resistance*p.conductance-p.inductance*p.capacitance*w^2+
        im*w*p.resistance*p.capacitance)
    particular = dc .+ p.amplitude .* real.(H .* cis.(w .* grid))
    if p.inductance == 0
        decay = (1+p.resistance*p.conductance)/(p.resistance*p.capacitance)
        values = particular .- (dc+p.amplitude*real(H)) .* exp.(-decay .* grid)
    else
        alpha = p.resistance/(2p.inductance)
        damped = sqrt(inv(p.inductance*p.capacitance)-alpha^2)
        B = -dc-p.amplitude*real(H)
        D = (alpha*B+p.amplitude*w*imag(H))/damped
        values = particular .+ exp.(-alpha .* grid) .* (B .* cos.(damped .* grid) .+
            D .* sin.(damped .* grid))
    end
    return reshape(values, 1, :)
end

function small_cases()
    return map(circuit_fixtures()) do fixture
        p, name = fixture.parameters, fixture.name
        nonlinear = !(name in ("native_rc", "native_rlc"))
        initial = nonlinear ? Dict("xdevice.voltage"=>0.0) : Dict("c1"=>0.0)
        p.inductance > 0 && (initial["l1"] = 0.0)
        build = () -> (; circuit=first(fixture.variants).compile(), initial,
            waveforms=Dict("v1"=>SinusoidalSource(p.amplitude,p.f0;offset=p.bias)))
        metadata = common_metadata(; f0=p.f0, unknowns=name=="native_rlc" ? 5 : 4,
            nonlinear, initial, sources=sinusoid_metadata(p), family=name)
        metadata["initial_conditions"] = p.inductance>0 ?
            Dict("c1"=>0.0,"l1"=>0.0) : Dict("c1"=>0.0)
        independent = if name in ("nonlinear_capacitor","diode_diffusion")
            (analysis,grid,tolerances) -> begin
                analysis==:td || return nothing
                converged_scalar_reference(name,p,grid;
                    error_atol=tolerances["error_atol"],
                    error_reltol=tolerances["error_reltol"])
            end
        else
            nothing
        end
        BenchmarkCase(name, small_body(name,p), build, ["a"], [:dc,:ac,:td],
            Dict("dc"=>1e-9, "ac"=>1e-9, "td"=>2e-5);
            metadata,
            reference=(analysis,grid)->small_reference(name,p,analysis,grid),
            independent_reference=independent)
    end
end

function diode_assembly(text, ports)
    registry = ModelRegistry()
    law = DiodeModel(Diode(; saturation_current=1e-6, thermal_voltage=0.1))
    register_model!(registry, ModelDefinition("benchmark.diode", 1, _ -> law;
        ports=[ModelPort("branch","p","n")], capabilities=[:dc,:ac,:td,:hb],
        energy=:passive, description="Unclipped Shockley diode without charge",
        validity="Finite representable Shockley current; no breakdown or junction charge"))
    instances = [instantiate_model(registry, "benchmark.diode", "xd$k";
        ports=Dict("branch"=>pair)) for (k,pair) in enumerate(ports)]
    return compile_models(ModelAssembly(registry, parse_netlist(text); instances))
end

function scaling_case(family, target)
    p = (; bias=0.1, amplitude=0.02, f0=1000.0)
    physical, julia = [sinusoid_card(p)], ["V1 s 0 DC $(p.bias) AC $(p.amplitude)"]
    initial, ports = Dict{String,Float64}(), Tuple{String,String}[]
    add(line) = (push!(physical,line); push!(julia,line))
    nonlinear = family in ("diode_ladder", "pulse_diode_bridge")
    if family in ("rc_ladder", "diode_ladder", "rlc_line")
        sections = family=="rlc_line" ? max(1,(target-2)÷3) :
            family=="diode_ladder" ? max(1,(target-2)÷2) : target-2
        for k in 1:sections
            previous = k==1 ? "s" : "n$(k-1)"
            if family=="rlc_line"
                add("R$k $previous r$k 20")
                add("L$k r$k n$k 1e-3")
                physical[end] *= " Rser=0 IC=0"
                initial["l$k"] = 0.0
            else
                add("R$k $previous n$k 100")
            end
            add("C$k n$k 0 1e-6")
            physical[end] *= " IC=0"
            initial["c$k"] = 0.0
            if family=="diode_ladder"
                push!(ports, ("n$k","0"))
                push!(physical, "Bd$k n$k 0 I=(1e-6*(exp(V(n$k)/0.1)-1))")
            end
        end
        probes = ["n1","n$(max(1,sections÷2))","n$sections"]
        unknowns = family=="rlc_line" ? 3sections+2 :
            family=="diode_ladder" ? 2sections+2 : sections+2
        sources = sinusoid_metadata(p)
        waveforms = () -> Dict("v1"=>SinusoidalSource(p.amplitude,p.f0;offset=p.bias))
    elseif family=="rc_mesh_2d"
        side = max(2,round(Int,sqrt(target)))
        for row in 1:side, col in 1:side
            node = "n$(row)_$col"
            add("C$(row)_$col $node 0 1e-6")
            physical[end] *= " IC=0"
            initial["c$(row)_$col"] = 0.0
            col<side && add("Rh$(row)_$col $node n$(row)_$(col+1) 100")
            row<side && add("Rv$(row)_$col $node n$(row+1)_$col 100")
        end
        add("Rdrive s n1_1 100")
        probes = ["n1_1", "n$(side÷2)_$(side÷2)", "n$(side)_$side"]
        unknowns = side^2+2
        sources = sinusoid_metadata(p)
        waveforms = () -> Dict("v1"=>SinusoidalSource(p.amplitude,p.f0;offset=p.bias))
    elseif family=="pulse_diode_bridge"
        cells = max(1,(target-2)÷6)
        physical[1] = "V1 s 0 DC -0.4 AC 0.02 PULSE(-0.4 0.4 0.0001 0.00002 0.00002 0.00046 0.001)"
        julia[1] = "V1 s 0 DC -0.4 AC 0.02"
        for k in 1:cells
            append!(ports, [("s","p$k"),("0","p$k"),("m$k","s"),("m$k","0")])
            add("Rload$k p$k m$k 1000")
            add("C$k p$k m$k 1e-6")
            physical[end] *= " IC=0"
            initial["c$k"] = 0.0
            for (j,(positive,negative)) in enumerate(ports[end-3:end])
                push!(physical, "Bd$(k)_$j $positive $negative I=(1e-6*(exp(V($positive,$negative)/0.1)-1))")
            end
        end
        probes = ["p1","m1","p$cells"]
        unknowns = 6cells+2
        sources = Dict("v1"=>Dict("kind"=>"pulse", "dc"=>-0.4, "ac_peak"=>0.02,
            "low"=>-0.4, "high"=>0.4, "delay"=>0.0001, "rise"=>0.00002,
            "fall"=>0.00002, "width"=>0.00046, "period"=>0.001))
        waveforms = () -> Dict("v1"=>PulseSource(-0.4,0.4,0.0001,0.00002,0.00002,0.00046,0.001))
    else
        throw(ArgumentError("unknown family $family"))
    end
    text = join(julia, '\n') * "\n"
    build = () -> (; circuit=nonlinear ? diode_assembly(text,ports) :
        compile_netlist(parse_netlist(text)), waveforms=waveforms(), initial)
    return BenchmarkCase("$(family)_$target", join(physical,'\n')*"\n", build,
        unique(probes), [:dc,:ac,:td], Dict("dc"=>1e-8,"ac"=>1e-8,"td"=>2e-5);
        metadata=common_metadata(; unknowns, nonlinear, initial, sources, family, size=target))
end

"""Return inexpensive registered workloads; optional generators return cases or vectors of cases."""
function benchmark_cases(; generators=[])
    registry = Dict{String,BenchmarkCase}()
    for case in small_cases()
        register_case!(registry,case)
    end
    for family in ("rc_ladder","rlc_line","diode_ladder","pulse_diode_bridge","rc_mesh_2d"),
            size in (100,1000,10000)
        register_case!(registry,scaling_case(family,size))
    end
    for generator in generators
        produced = generator()
        for case in (produced isa BenchmarkCase ? [produced] : produced)
            register_case!(registry,case)
        end
    end
    return registry
end

end
