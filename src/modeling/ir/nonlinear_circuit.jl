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
Precomputed stamping data for all devices of one concrete model type with `N`
local coordinates and `R` equation rows (see `NonlinearEvaluator`). Per device
`d`, local coordinate `j` is `sum(mapval[e]*x[mapcol[e]])` over
`e in mapptr[(d-1)N+j]:mapptr[(d-1)N+j+1]-1`; `stamp[stampptr[d]+(i-1)*ne+(e-e0)]`
is the `nonzeros` index of `(rows[(d-1)R+i], mapcol[e])` in the Jacobian pattern,
with `e0 = mapptr[(d-1)N+1]` and `ne` the device's number of map entries.
"""
struct _DeviceGroup{M,N,R}
    models::Vector{M}
    blocks::Vector{Int}
    rows::Vector{Int}
    mapptr::Vector{Int}
    mapcol::Vector{Int}
    mapval::Vector{Float64}
    stampptr::Vector{Int}
    stamp::Vector{Int}
    storage::Vector{Bool}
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
without storage (their charge Jacobian is never stamped).
"""
struct _TerminalGroup{M,L}
    models::Vector{M}
    blocks::Vector{Int}
    rows::Vector{Int}
    cols::Vector{Int}
    stamp::Vector{Int}
    charged::Vector{Bool}
end

"""
Compile-time sparse assembly of a `CompiledNonlinearCircuit`: the fixed union
Jacobian `pattern` (structure of `E`, `K`, every device footprint and the full
diagonal), `E`/`K` scattered onto it, typed device groups (`_DeviceGroup` for
`BranchConstitutive`, `_TerminalGroup` for `TerminalDevice`), and the few
algebraic rows whose index-1 property depends on the state (`index_check`).
"""
struct _NonlinearAssembly{G<:Tuple}
    pattern::SparseMatrixCSC{Float64,Int}
    dq0::Vector{Float64}
    df0::Vector{Float64}
    groups::G
    limiting::Bool
    index_check::SparseMatrixCSC{Float64,Int}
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
end
