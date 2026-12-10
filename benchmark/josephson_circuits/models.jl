module JosephsonBenchmarkModels

using LinearAlgebra
using TOML

export CaseSpec, Solution, case_registry, case_by_name, case_metadata,
       with_harmonics, load_backend!, prepare_backend, solve_backend,
       reference_solution, audit_solution

# v0.5.4 deliberately rounds phi0 differently from Phi0/(2π).
const PHI_BAR = 3.29105976e-16
# Upstream revision required by CircuitDynamics' `solve_hb(...; backend=:josephson)`.
const JC_BACKEND_REVISION = "0e7bb92f174f82b434e6834dd24fedda407c3f54"
const ENGINES = (:circuitdynamics, :josephson, :circuitdynamics_josephson)
const _BACKEND = Ref{Symbol}(:none)
const _BACKEND_MODULE = Ref{Module}()
# SuperconductingDevices (the RCSJ model) for the CircuitDynamics engines.
const _DEVICES_MODULE = Ref{Module}()

function _positive(value, label; zero=false)
    value isa Real && !(value isa Bool) ||
        throw(ArgumentError("$label must be a real scalar"))
    x = Float64(value)
    isfinite(x) && (zero ? x >= 0 : x > 0) ||
        throw(ArgumentError("$label must be finite and $(zero ? "nonnegative" : "positive")"))
    return x
end

function _integer(value, label; minimum=0, maximum=4096)
    value isa Integer && !(value isa Bool) && minimum <= value <= maximum ||
        throw(ArgumentError("$label must be an integer in $minimum:$maximum"))
    return Int(value)
end

function _toml_safe(x)
    if x isa AbstractDict
        return all(k isa String && _toml_safe(v) for (k,v) in x)
    elseif x isa AbstractVector
        return all(_toml_safe, x)
    end
    return x isa Union{String,Bool,Integer} ||
           (x isa AbstractFloat && isfinite(x))
end

struct CaseSpec
    name::String
    family::Symbol
    analysis::Symbol
    cells::Int
    harmonics::Int
    parameters::Dict{String,Float64}
    frequencies_hz::Vector{Float64}
    function CaseSpec(name, family::Symbol, analysis::Symbol, cells, harmonics,
                      parameters, frequencies_hz)
        name isa AbstractString && occursin(r"^[a-z0-9_]+$", name) ||
            throw(ArgumentError("case name must be a nonempty lowercase identifier"))
        family in (:lc_ladder, :rlc_ladder, :single_jj, :jj_ladder) ||
            throw(ArgumentError("unsupported physical family $family"))
        analysis in (:ac, :dc, :hb) || throw(ArgumentError("unsupported analysis $analysis"))
        n = _integer(cells, "cells"; minimum=1, maximum=128)
        h = _integer(harmonics, "harmonics"; maximum=511)
        analysis == :hb ? h >= 1 || throw(ArgumentError("HB needs positive harmonics")) :
            h == 0 || throw(ArgumentError("DC/AC do not retain pump harmonics"))
        family in (:lc_ladder, :rlc_ladder) ?
            analysis == :ac || throw(ArgumentError("linear ladders are AC fixtures")) :
            analysis in (:dc, :hb) || throw(ArgumentError("JJ fixtures use nonlinear DC/HB"))
        family == :single_jj && n != 1 && throw(ArgumentError("single JJ has one cell"))
        family == :jj_ladder && analysis != :hb &&
            throw(ArgumentError("source-coupled JJ ladder is pump-only HB"))
        p = Dict{String,Float64}(String(k)=>_positive(v, String(k); zero=true)
                                  for (k,v) in parameters)
        required = family in (:lc_ladder, :rlc_ladder) ?
            ["port_resistance_ohm", "series_inductance_h", "shunt_capacitance_f",
             "series_resistance_ohm"] :
            ["port_resistance_ohm", "critical_current_a", "junction_resistance_ohm",
             "junction_capacitance_f", "phi_bar_wb", "dc_current_a", "peak_current_a"]
        family == :jj_ladder && append!(required,
            ["coupling_capacitance_f", "ground_capacitance_f"])
        all(haskey(p,k) for k in required) || throw(ArgumentError("missing physical parameters"))
        for key in setdiff(required,
                ["series_resistance_ohm", "junction_capacitance_f", "dc_current_a",
                 "peak_current_a"])
            _positive(p[key], key)
        end
        if family in (:single_jj, :jj_ladder)
            p["phi_bar_wb"] == PHI_BAR || throw(ArgumentError("use exact JC v0.5.4 phi0"))
            p["dc_current_a"] + p["peak_current_a"] < p["critical_current_a"] ||
                throw(ArgumentError("fixture requires a subcritical librating drive"))
            family == :single_jj &&
                p["junction_resistance_ohm"] != p["port_resistance_ohm"] &&
                throw(ArgumentError("single JJ uses exactly one matched port/junction resistor"))
            family == :jj_ladder && p["dc_current_a"] != 0 &&
                throw(ArgumentError("ladder's omitted node-flux DC gauge requires unbiased drive"))
            analysis == :dc && p["peak_current_a"] != 0 &&
                throw(ArgumentError("DC fixture cannot have an AC drive"))
        elseif family == :lc_ladder
            p["series_resistance_ohm"] == 0 ||
                throw(ArgumentError("lossless LC family cannot have series resistance"))
        else
            _positive(p["series_resistance_ohm"], "RLC series resistance")
        end
        f = [_positive(v, "frequency Hz"; zero=analysis == :dc) for v in frequencies_hz]
        !isempty(f) && issorted(f) && allunique(f) ||
            throw(ArgumentError("frequency grid must be nonempty, unique and increasing"))
        analysis == :dc && f != [0.0] && throw(ArgumentError("DC grid must be [0]"))
        analysis == :hb && length(f) != 1 && throw(ArgumentError("HB uses one fundamental"))
        isfinite(2π*maximum(f)*max(1,h)) ||
            throw(ArgumentError("angular-frequency grid exceeds Float64 range"))
        new(String(name), family, analysis, n, h, p, f)
    end
end

"""
Physical probe rows and analysis-axis columns. AC/DC axes are Hz; HB axes are
nonnegative integer harmonic numbers represented as Float64. Positive HB
coefficients are half-peak; physical DC coefficients are real. `atol` contains
per-probe physical error floors, not solver residual tolerances.
"""
struct Solution
    axis::Vector{Float64}
    names::Vector{String}
    values::Matrix{ComplexF64}
    atol::Vector{Float64}
    metadata::Dict{String,Any}
    function Solution(axis, names, values, atol, metadata=Dict{String,Any}())
        x = [_positive(v, "solution axis"; zero=true) for v in axis]
        !isempty(x) && issorted(x) && allunique(x) ||
            throw(ArgumentError("solution axis must be nonempty, unique and increasing"))
        labels = String.(names)
        !isempty(labels) && allunique(labels) && all(!isempty, labels) ||
            throw(ArgumentError("solution probes must be nonempty and unique"))
        v = Matrix{ComplexF64}(values)
        size(v) == (length(labels), length(x)) || throw(DimensionMismatch("probe/axis shape"))
        all(isfinite, v) || throw(ArgumentError("nonfinite solution"))
        floors = [_positive(a, "physical probe error floor") for a in atol]
        length(floors) == length(labels) || throw(DimensionMismatch("one floor per probe"))
        m = Dict{String,Any}(metadata)
        _toml_safe(m) || throw(ArgumentError("solution metadata must be finite and TOML-safe"))
        new(x, labels, v, floors, m)
    end
end

"""
Load one engine in a worker; selecting another requires a fresh process.
The CircuitDynamics engines also import SuperconductingDevices (the RCSJ
model); `:circuitdynamics_josephson` adds the pinned upstream JosephsonCircuits
revision, which activates the package's JC HB backend.
"""
function load_backend!(backend::Symbol)
    backend in ENGINES || throw(ArgumentError("unknown backend $backend"))
    _BACKEND[] in (:none,backend) || throw(ArgumentError("backend isolation requires a fresh worker"))
    if _BACKEND[] == :none
        packages = backend == :circuitdynamics ? (:CircuitDynamics, :SuperconductingDevices) :
            backend == :josephson ? (:JosephsonCircuits,) :
            (:CircuitDynamics, :SuperconductingDevices, :JosephsonCircuits)
        for package in packages
            Base.eval(@__MODULE__, Expr(:import, Expr(:., package)))
        end
        _BACKEND_MODULE[] = getfield(@__MODULE__, first(packages))
        backend == :josephson || (_DEVICES_MODULE[] = getfield(@__MODULE__, :SuperconductingDevices))
        _BACKEND[] = backend
    end
    mod = _BACKEND_MODULE[]
    backend == :josephson && Base.pkgversion(mod) != v"0.5.4" &&
        throw(ArgumentError("JosephsonCircuits must be exactly 0.5.4"))
    backend == :josephson && mod.phi0 != PHI_BAR &&
        throw(ArgumentError("JosephsonCircuits phi0 does not match fixture physics"))
    backend == :circuitdynamics_josephson &&
        Base.get_extension(mod, :CircuitDynamicsJosephsonCircuitsExt) === nothing &&
        throw(ArgumentError("the CircuitDynamics JosephsonCircuits extension did not load"))
    return mod
end

function _require_backend(backend)
    backend in ENGINES || throw(ArgumentError("unknown backend $backend"))
    _BACKEND[] == backend || throw(ArgumentError("call load_backend!($backend) first"))
    return _BACKEND_MODULE[]
end

function prepare_backend(backend::Symbol, case::CaseSpec)
    _require_backend(backend)
    backend == :circuitdynamics_josephson && case.analysis != :hb &&
        throw(ArgumentError("the CircuitDynamics JosephsonCircuits backend is HB-only"))
    # Imports at runtime create new methods; invokelatest crosses that world boundary.
    return Base.invokelatest(backend == :josephson ? _prepare_josephson : _prepare_circuitdynamics, case)
end

function solve_backend(backend::Symbol, prepared; tolerance=1e-10)
    _require_backend(backend)
    tol = _positive(tolerance, "solver tolerance")
    tol <= 1e-3 || throw(ArgumentError("solver tolerance exceeds correctness-fixture limit"))
    backend == :josephson && return Base.invokelatest(_solve_josephson, prepared, tol)
    return Base.invokelatest(_solve_circuitdynamics, prepared, tol;
        hb_backend=backend == :circuitdynamics ? :native : :josephson)
end

include("cases.jl")
include("circuitdynamics.jl")
include("josephson.jl")

end
