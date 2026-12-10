# Public API for model packages: validation helpers, catalog registration and
# the extension points through which analyses consult package-defined models
# (see the "Writing a model package" section of the Models page of the manual).

export register_catalog_model!, AbstractTransientEvent

@static if VERSION >= v"1.11.0-DEV.469"
    eval(Meta.parse("public check_real, check_integer, declared_values, parameter_table, primal_value, " *
        "hb_backend_descriptor, lc_section_descriptor, solve_inductor_attachments"))
end

"""
    CircuitDynamics.check_real(value, name; minimum=-Inf, strict=false, bool=false) -> Float64

Validated model parameter: a finite real at least `minimum` (greater than it
with `strict=true`), returned as `Float64`. Anything else is an
`ArgumentError` naming `name`. `Bool` values are rejected unless `bool=true`.
"""
check_real(value, name; minimum=-Inf, strict=false, bool::Bool=false) =
    _check_real(value, name; minimum, strict, bool)

"""
    CircuitDynamics.check_integer(value, name; minimum=0) -> Int

Validated integer option (not a `Bool`) between `minimum` and `typemax(Int)`;
anything else is an `ArgumentError` naming `name`.
"""
check_integer(value, name; minimum=0) = _hb_integer(value, name; minimum)

"""
    CircuitDynamics.declared_values(specs, kw; generic=false) -> NamedTuple

Validated values of every declared parameter. `specs` is a named tuple of
parameter tables `(name=(unit="ohm", default=1.0, lower=0, strict_lower=true), …)`
(bounds `lower`, `upper`, `strict_lower`, `strict_upper` are optional) and `kw`
the constructor keywords, which override the defaults; unknown names are an
`ArgumentError`. Values are `Float64`; with `generic=true` forward-mode duals
are kept so parameters can carry tangents. The same `specs` give the catalog
parameter tables through [`CircuitDynamics.parameter_table`](@ref).
"""
declared_values(specs::NamedTuple, kw; generic::Bool=false) = _declared_values(specs, kw; generic)

"""
    CircuitDynamics.parameter_table(specs) -> Vector{NamedTuple}

Catalog `parameters` tables (`name`, `unit`, `default` and bounds) of declared
parameter `specs` (see [`CircuitDynamics.declared_values`](@ref)), for
[`register_catalog_model!`](@ref).
"""
parameter_table(specs::NamedTuple) = _parameter_table(specs)

"""
    CircuitDynamics.primal_value(x) -> Real

Plain real value of a number passed to a device or constitutive kernel: the
analyses evaluate kernels with `Float64`, forward-mode duals and other internal
number types. Use it for branch decisions (`primal_value(x) > 0 ? … : …`) so a
kernel stays generic in the number type.
"""
@inline primal_value(x) = _dvalue(x)

"""
    register_catalog_model!(factory, definition; catalog, id, version, description,
        capabilities, validity, energy, noise, parameters, ports | terminals,
        required_terminals, reducible) -> nothing

Register one model of a package catalog. `factory(parameters::Dict)` realizes
the model (`parameters` maps parameter names to values); `definition` is its
trusted factory key (the TOML `definition` field). The keywords are the catalog
entry in the TOML schema of `models/catalog.toml` (parameter, port and terminal
tables as named tuples; see [`CircuitDynamics.parameter_table`](@ref)).
`catalog` names the package catalog (a `Symbol`; `:main` and `:semiconductor`
are reserved for the built-in models).

Registered models are part of [`load_model_catalog`](@ref)`()`, of the default
registry of [`run_netlist`](@ref) and [`spice_compile`](@ref), and of
`BUILTIN_MODEL_FACTORIES` (so TOML catalogs may reference `definition`). Call it
from the package's `__init__` (registrations made while precompiling are not
saved); registering the same `definition` again in the same catalog replaces
the earlier entry. [`write_model_catalog`](@ref)`(path, catalog)` writes the
catalog as TOML.
"""
function register_catalog_model!(factory::Function, definition::AbstractString; catalog::Symbol, fields...)
    catalog in (:main, :semiconductor) &&
        throw(ArgumentError("catalog $catalog is reserved for the built-in models; use the package's own catalog name"))
    lock(_DEFAULT_CATALOG_LOCK) do
        _add_catalog_declaration!(factory, catalog, definition, fields; replace=true)
    end
    return nothing
end

"""
    CircuitDynamics.hb_backend_descriptor(model) -> NamedTuple or nothing

Extension point: a backend-neutral description of a constitutive `model` for
external harmonic-balance backends, or `nothing` (the default) when the model
has none. The fields depend on `kind`; SuperconductingDevices describes its
RCSJ junction as `(; kind=:rcsj, critical_current, resistance, capacitance,
phi_bar)`. The JosephsonCircuits backend lowers models by tracing their kernels
and does not require a descriptor.
"""
hb_backend_descriptor(model) = nothing

"""
    CircuitDynamics.lc_section_descriptor(model) -> NamedTuple or nothing

Extension point for nonlinear LC sections ([`compile_lc_section`](@ref)): the
flux law of a lossless two-terminal inductor `model`, as
`(; geometric_inductance, kinetic_inductance, current_scale)` for the cubic
kinetic law `Φ(i) = (Lg+Lk)·i + Lk·i³/(3·I*²)`, or `nothing` (the default) when
the model cannot be a section inductor. SuperconductingDevices implements it
for `KineticInductor`.
"""
lc_section_descriptor(model) = nothing

"""
    CircuitDynamics.solve_inductor_attachments(attachment, circuit::LinearCircuit, times; nanowires, kwargs...)

Extension point behind `solve_transient(circuit, times; nanowires)`: integrate
a linear circuit whose inductors carry the event-device attachments
`nanowires` (host inductor name → attachment). It is called with one of the
attachment values as `attachment`, so a package adds a method for its
attachment types (SuperconductingDevices: `HotspotModel` and
`HotspotAttachment`), and receives every `solve_transient` keyword
(`waveforms`, `initial`, `method`, `maxstep`, `breakpoints`, `maxsteps`,
`initial_atol`, `initial_rtol`, `rtol`, `atol`, `resistance_atol`, `minstep`,
`maxiters`). It returns a [`TransientResult`](@ref).
"""
function solve_inductor_attachments(attachment, circuit, times; kwargs...)
    throw(ArgumentError("nanowires must contain HotspotModel or HotspotAttachment values, " *
        "got $(typeof(attachment)); hotspot attachments are provided by SuperconductingDevices.jl " *
        "(run `using SuperconductingDevices`)"))
end

"""
    AbstractTransientEvent

Supertype of the discrete events listed in transient results: located device
events of the adaptive engine ([`TransientEvent`](@ref)) and package-defined
records in `TransientResult.events` (e.g. `HotspotEvent` of
SuperconductingDevices). Every subtype has a `time` field in seconds.
"""
abstract type AbstractTransientEvent end
