# Times JosephsonCircuits `hbnlsolve` alone on the benchmark's JJ fixtures, through
# the same tuple-circuit call as the direct JosephsonCircuits adapter, in whichever
# environment is active. Running it in both environments separates the cost of the
# upstream revision from CircuitDynamics' lowering and checks:
#
#   julia --project=benchmark/josephson_circuits/josephson_env \
#       benchmark/josephson_circuits/josephson_revision_timing.jl jj_ladder_n64_h15
#   julia --project=benchmark/josephson_circuits/josephson_backend_env \
#       benchmark/josephson_circuits/josephson_revision_timing.jl jj_ladder_n64_h15
#
# The newer revision's reduced flux quantum differs from the fixture's in the ninth
# digit, so this is a timing diagnostic only; accuracy is established by run.jl.
# Run with one thread and inside the benchmark lock when the times are quoted.
using Pkg, Printf, Statistics
import JosephsonCircuits
include("models.jl")
using .JosephsonBenchmarkModels
const Models = JosephsonBenchmarkModels
const JC = JosephsonCircuits
# Reuse the adapter's circuit construction without its exact-release check.
Models._BACKEND_MODULE[] = JC

const TOLERANCE = 1e-8
revision = something(only(i for i in values(Pkg.dependencies()) if i.name == "JosephsonCircuits").git_revision,
    "registered release")
# The newer revision renamed `ftol` to `atol`.
const STOP = isdefined(JC, :NewtonKrylov) ? (; atol=TOLERANCE) : (; ftol=TOLERANCE)

for name in (isempty(ARGS) ? ["jj_ladder_n16_h15", "jj_ladder_n64_h7", "jj_ladder_n64_h15"] : ARGS)
    case = case_by_name(name)
    case.analysis == :hb || throw(ArgumentError("$name is not an HB case"))
    prepared = Models._prepare_josephson(case)
    solve() = JC.hbnlsolve((2π * only(case.frequencies_hz),), (case.harmonics,), prepared.sources,
        prepared.circuit, Dict(); dc=case.family != :jj_ladder, odd=true, even=true, STOP...)
    for _ in 1:3
        solve()
    end
    samples = [@timed(solve()) for _ in 1:15]
    @printf("%-20s JosephsonCircuits %s (%s): hbnlsolve median %.2f ms (min %.2f), %.2f MB\n",
        name, pkgversion(JC), revision, 1e3median(getfield.(samples, :time)),
        1e3minimum(getfield.(samples, :time)), median(getfield.(samples, :bytes)) / 1e6)
end
