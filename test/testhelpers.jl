# Shared helpers of the test suite (included by runtests.jl and by test files
# that are also run on their own).

"""
    timing_tests_enabled() -> Bool

Whether wall-clock assertions (speed ratios, scaling exponents, time limits)
run. They are calibrated on the reference Apple Silicon (macOS aarch64)
machine and run there outside CI; shared CI runners are too noisy for them.
Set `CIRCUITDYNAMICS_TIMING_TESTS=1` to force them on anywhere. Correctness
and allocation assertions never depend on this.
"""
function timing_tests_enabled()
    get(ENV, "CIRCUITDYNAMICS_TIMING_TESTS", "0") == "1" && return true
    return Sys.isapple() && Sys.ARCH === :aarch64 && get(ENV, "CI", "") != "true"
end
