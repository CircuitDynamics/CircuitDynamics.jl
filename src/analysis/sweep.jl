export sweep, SweepError

"""
    SweepError(index, value, error)

Raised by `sweep` when evaluating the point `value` (at linear `index` of the
parameter array) threw `error`. It is always the first failing point in sweep
order, independent of threading.
"""
struct SweepError <: Exception
    index::Int
    value::Any
    error::Any
end
Base.showerror(io::IO, e::SweepError) =
    (print(io, "sweep point ", e.index, " (", repr(e.value), ") failed: "); showerror(io, e.error))

"""
    sweep(f, values; threads=true, ntasks=Threads.nthreads(), setup=nothing) -> Array

Evaluate `f` at every parameter point of `values` (any iterable; e.g. a range,
a vector of `NamedTuple`s or `Iterators.product(a, b)` for grids) and return the
results in the same order and shape as `collect(values)`. Typical points build a
circuit (netlist text, `Netlist`, `ModelAssembly`), compile it and run an
analysis, e.g. a `.step`-style parameter sweep or Monte Carlo:

```julia
gains = sweep(r -> solve_dc(compile_netlist(netlist_with(r))).state[3], 1e3:1e3:1e4)
```

With `threads=true` and several Julia threads, points are claimed in
increasing order by `ntasks` tasks. Each point builds its own compiled circuit,
evaluator and `LinearSolveCache` inside `f`, so results are identical to the
serial sweep (`threads=false`) and independent of the thread count, provided
`f` depends only on its point (no shared mutable state).

`setup` (optional) is called once per task, `state = setup()`, and `f` is then
called as `f(value, state)`. Use it for per-task scratch objects that are
expensive to build and safe to reuse (a model registry, a parsed base netlist,
preallocated buffers). State that carries numerical history between points (for
example a `LinearSolveCache` whose refactorizations reuse an earlier pivot
order) can make results depend on which task ran which points; keep such state
per point when bitwise reproducibility matters.

The first failing point (in sweep order) raises `SweepError(index, value,
error)`; with threads, points after it are not started. Errors thrown by
`setup` propagate unchanged. The element type of
the result is the narrowest common type of the returned values (as for
`map`).
"""
function sweep(f, values; threads::Bool=true, ntasks::Integer=Threads.nthreads(), setup=nothing)
    ntasks >= 1 || throw(ArgumentError("ntasks must be positive"))
    points = collect(values)
    results = similar(points, Any)
    n = length(points)
    tasks = threads ? min(Int(ntasks), n) : 1
    if tasks <= 1
        state = setup === nothing ? nothing : setup()
        for i in 1:n
            ok, value = _sweep_point(f, points[i], state, setup)
            ok || throw(SweepError(i, points[i], value))
            results[i] = value
        end
    else
        next = Threads.Atomic{Int}(1)
        failed = Threads.Atomic{Int}(n + 1)
        errors = Vector{Any}(nothing, n)
        setup_errors = Vector{Any}(nothing, tasks)
        @sync for task in 1:tasks
            Threads.@spawn begin
                state = nothing
                initialized = false
                while true
                    i = Threads.atomic_add!(next, 1)
                    (i > n || i > failed[]) && break
                    if !initialized
                        initialized = true
                        if setup !== nothing
                            state = try
                                setup()
                            catch e
                                setup_errors[task] = e
                                Threads.atomic_min!(failed, 0)
                                break
                            end
                        end
                    end
                    ok, value = _sweep_point(f, points[i], state, setup)
                    if ok
                        results[i] = value
                    else
                        errors[i] = value
                        Threads.atomic_min!(failed, i)
                    end
                end
            end
        end
        for e in setup_errors
            e === nothing || throw(e)
        end
        first_failure = failed[]
        first_failure <= n && throw(SweepError(first_failure, points[first_failure], errors[first_failure]))
    end
    return n == 0 ? results : map(identity, results)
end

function _sweep_point(f, point, state, setup)
    try
        return true, (setup === nothing ? f(point) : f(point, state))
    catch e
        return false, e
    end
end
