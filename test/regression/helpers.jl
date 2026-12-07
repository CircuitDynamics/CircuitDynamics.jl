module GoldenHelpers

using Test

export common_grid, check_physical, check_ac, read_complex, observable

read_complex(table, key) = complex.(table[key * "_real"], table[key * "_imag"])
observable(result, probe) = probe["kind"] == "voltage" ?
    CircuitDynamics.node_voltage(result, probe["positive"], probe["negative"]) :
    CircuitDynamics.branch_current(result, probe["branch"])

"""
Piecewise-linear resampling without extrapolation. Nothing here depends on
internal timesteps, storage layout, matrix representation, or solver method.
"""
function common_grid(time, values, grid)
    length(time) == length(values) || throw(DimensionMismatch("time/value length"))
    length(time) >= 2 && all(diff(time) .> 0) ||
        throw(ArgumentError("strictly increasing sample times required"))
    first(time) <= first(grid) <= last(grid) <= last(time) ||
        throw(ArgumentError("reference grid must be contained in the waveform"))
    return map(grid) do t
        k = clamp(searchsortedlast(time, t), 1, length(time) - 1)
        weight = (t - time[k]) / (time[k + 1] - time[k])
        (1 - weight) * values[k] + weight * values[k + 1]
    end
end

function check_physical(actual, expected; atol, rtol)
    a = actual isa Number ? [actual] : collect(actual)
    e = expected isa Number ? [expected] : collect(expected)
    @test length(a) == length(e)
    @test all(isfinite, a)
    length(a) == length(e) || return
    # A pointwise floor in physical units keeps zeros and small harmonics useful.
    scaled_error = maximum(abs.(a .- e) ./ (atol .+ rtol .* abs.(e)))
    @test scaled_error <= 1
end

function check_ac(actual, expected; atol, rtol, phase_atol)
    check_physical(actual, expected; atol, rtol)
    check_physical(abs.(actual), abs.(expected); atol, rtol)
    significant = findall(v -> abs(v) > 100atol, expected)
    isempty(significant) && return
    # Wrapped phase avoids a spurious failure across the +/-pi branch cut.
    @test maximum(abs, angle.(actual[significant] .* conj.(expected[significant]))) <= phase_atol
end

import CircuitDynamics

end
