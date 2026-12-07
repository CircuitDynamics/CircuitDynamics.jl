function measure(f, repeats)
    for _ in 1:3
        f()
    end
    seconds = Float64[]
    for _ in 1:repeats
        # Compilation and collection of previous samples are outside the timed region.
        GC.gc()
        start = time_ns()
        result = f()
        push!(seconds, (time_ns() - start) / 1e9)
        all(isfinite, result isa Network ? result.s : result) || error("nonfinite benchmark output")
    end
    sort!(seconds)
    return isodd(repeats) ? seconds[(repeats + 1) ÷ 2] :
           (seconds[repeats ÷ 2] + seconds[repeats ÷ 2 + 1]) / 2
end
