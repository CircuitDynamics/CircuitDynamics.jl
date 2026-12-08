_hb_model_descriptor(::AbstractConstitutiveModel) = nothing

function _hb_model_descriptor(m::BranchConstitutive{<:_JosephsonKernel})
    k = m.kernel
    return (; kind=:rcsj, critical_current=k.critical_current,
        resistance=k.resistance, capacitance=k.capacitance, phi_bar=k.phi_bar)
end

function _solve_hb_backend(::Val{backend}, p::NonlinearHBProblem; kwargs...) where {backend}
    backend === :josephson && throw(ArgumentError(
        "backend=:josephson requires JosephsonCircuits; install the supported revision " *
        "and run `using JosephsonCircuits` before calling solve_hb " *
        "(see the JosephsonCircuits backend guide)"))
    throw(ArgumentError("unknown HB backend $(repr(backend)); use :native or :josephson"))
end
