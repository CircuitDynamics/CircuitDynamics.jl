export CompiledNonlinearCircuit

"""
One constitutive device in the assembled MNA. `map` (`ncoord × n`) maps the
global state to the local coordinates `[v, i, states...]`: the branch voltage
row has at most two `±1` entries, current/internal rows one entry. It is stored
as the transpose of an `n × ncoord` CSC matrix, so its size is independent of
`n`; use generic operations (`map*x`, `map[1,:]`, `Matrix(map)`).
"""
struct _ConstitutiveBlock
    instance::ModelInstance
    map::Transpose{Float64,SparseMatrixCSC{Float64,Int}}
    rows::Vector{Int}
    current::Int
end

"""
One `TerminalDevice` instance in the assembled MNA. Local coordinate `j`
(terminal node voltage, then internal state) is the global unknown `cols[j]`
(`0` for a terminal bound to ground, which reads `0`); local equation row `i`
(terminal KCL row, then internal state row) adds into global row `rows[i]`
(`0` for ground: dropped). `states` are the global unknown/row indices of the
internal states.
"""
struct _TerminalBlock
    instance::ModelInstance
    rows::Vector{Int}
    cols::Vector{Int}
    states::Vector{Int}
end

"""
Precomputed stamping data for all `TerminalDevice`s of one concrete type with
`L` local coordinates (= rows). Per device `d` the slices
`(d-1)L+1:dL` of `rows`/`cols` hold its global rows/columns and
`stamp[(d-1)L²+i+(j-1)L]` the `nonzeros` index of `(rows[i], cols[j])` in the
Jacobian pattern (`0` when either is ground). `charged[d]` is false for devices
without storage (or with charges folded into `E`): neither `q` nor the charge
Jacobian is stamped. The nonzero stamps are also kept compressed, in
increasing local order: device `d` owns `sptr[d]:sptr[d+1]-1` of `sk` (local
index `i+(j-1)L`) / `ss` (nonzeros index), and `rptr[d]:rptr[d+1]-1` of `rk`
(local row) / `rr` (global row).
"""
struct _TerminalGroup{M,L}
    models::Vector{M}
    blocks::Vector{Int}
    rows::Vector{Int}
    cols::Vector{Int}
    stamp::Vector{Int}
    charged::Vector{Bool}
    sptr::Vector{Int}
    sk::Vector{Int}
    ss::Vector{Int}
    rptr::Vector{Int}
    rk::Vector{Int}
    rr::Vector{Int}
end

"""
Compile-time sparse assembly of a `CompiledNonlinearCircuit`: the fixed union
Jacobian `pattern` (structure of `E`, `K`, every device footprint and the full
diagonal), `E`/`K` scattered onto it, typed device groups (`_TerminalGroup`; `BranchConstitutive`
models are evaluated through their terminal-device realization), and the few
algebraic rows whose index-1 property depends on the state (`index_check`).
`scalar_type` records the device-parameter promotion for state-aware evaluator
construction; it is never consulted during hot-path stamping.
"""
struct _NonlinearAssembly
    pattern::SparseMatrixCSC{Float64,Int}
    dq0::Vector{Float64}
    df0::Vector{Float64}
    groups::Vector{Any}
    limiting::Bool
    index_check::SparseMatrixCSC{Float64,Int}
    scalar_type::DataType
end

"""Owned general MNA: d(q(x))/dt+f(x)=source. No nodal reduction of phase/flux.
`blocks` lists `BranchConstitutive` instances (with a branch-current unknown),
`devices` the N-terminal `TerminalDevice` instances (KCL contributions on their
terminal nodes plus internal-state unknowns/rows)."""
struct CompiledNonlinearCircuit
    netlist::_ModelPrimitiveData
    nodes::Vector{String}
    branches::Vector{String}
    K::SparseMatrixCSC{Float64,Int}
    E::SparseMatrixCSC{Float64,Int}
    source_stamps::Dict{String,Vector{Float64}}
    instances::Vector{ModelInstance}
    blocks::Vector{_ConstitutiveBlock}
    unknown_names::Vector{String}
    unknown_quantities::Vector{Symbol}
    unknown_units::Vector{Symbol}
    row_names::Vector{String}
    row_quantities::Vector{Symbol}
    row_units::Vector{Symbol}
    storage_row_names::Vector{String}
    storage_row_units::Vector{Symbol}
    storage::SparseMatrixCSC{Float64,Int}
    storage_names::Vector{String}
    storage_units::Vector{Symbol}
    row_scales::Vector{Float64}
    state_scales::Vector{Float64}
    dynamic::SparseMatrixCSC{Float64,Int}
    differential::SparseMatrixCSC{Float64,Int}
    algebraic::SparseMatrixCSC{Float64,Int}
    assembly::_NonlinearAssembly
    devices::Vector{_TerminalBlock}
    capabilities::Vector{Symbol}     # analyses every instance supports (checked once)
    multiports::Vector{_ModelBlock}  # power-wave multiports lowered in their own coordinates
    linear_blocks::Vector{Any}  # frequency-domain LinearBlocks (DC/AC/HB)
end

export CompiledModelCircuit

"""
Linear model circuit (`compile_models` of an assembly without nonlinear
devices): the unified compiled DAE (`CompiledNonlinearCircuit`, sparse `K`/`E`,
power-wave multiports lowered in their own coordinates) plus linear-model
metadata. DC, peak AC, exact LTI harmonic balance and TD use the shared linear
frequency solver and the unified transient engine. Unknowns are nodes,
primitive L/V currents, model port currents, then model states
(`unknown_kinds`); `poles`/`stationarity` describe the reduced dynamics.
Every other property reads the underlying DAE (`circuit.dae`).
"""
mutable struct CompiledModelCircuit
    dae::CompiledNonlinearCircuit
    unknown_kinds::Vector{Symbol}
    energy_supported::Bool
    poles_cache::Union{Nothing,Vector{ComplexF64}}
end

function Base.getproperty(c::CompiledModelCircuit, name::Symbol)
    name in (:dae, :unknown_kinds, :energy_supported, :poles_cache) && return getfield(c, name)
    name === :blocks && return getfield(c, :dae).multiports
    name === :poles && return _model_poles!(c)
    name === :stationarity && return _model_stationarity(_model_poles!(c))
    return getproperty(getfield(c, :dae), name)
end
Base.propertynames(c::CompiledModelCircuit) =
    (:dae, :unknown_kinds, :energy_supported, :blocks, :poles, :stationarity,
     fieldnames(CompiledNonlinearCircuit)...)
