function _solve_hb_backend(::Val{backend}, p::NonlinearHBProblem; kwargs...) where {backend}
    backend === :josephson && throw(ArgumentError(
        "backend=:josephson requires JosephsonCircuits; install the supported revision " *
        "and run `using JosephsonCircuits` before calling solve_hb " *
        "(see the JosephsonCircuits backend guide)"))
    throw(ArgumentError("unknown HB backend $(repr(backend)); use :native or :josephson"))
end
