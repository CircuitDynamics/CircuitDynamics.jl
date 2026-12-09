using Test
include("protocol.jl")
include("report.jl")

function fixture_solution(axis=[0.0, 1.0]; coefficients=ComplexF64[0.1, 0.2 + 0.1im])
    return (axis=axis, names=["v1"], values=reshape(coefficients, 1, :),
        atol=[1e-5], metadata=Dict{String,Any}("analysis" => "hb"))
end

@testset "Josephson comparison protocol" begin
    solution = fixture_solution()
    encoded = solution_dict(solution)
    @test read_solution(encoded).values == solution.values
    @test read_solution(encoded).axis == solution.axis
    @test periodic_waveform(solution; samples=8)[1, 1] ≈ 0.5
    @test all(==(0.1), periodic_waveform(fixture_solution([0.0]; coefficients=[0.1 + 0im])))
    @test_throws ArgumentError positive_integer(true, "observations")
    @test_throws ArgumentError positive_integer(0, "observations")
    @test_throws ArgumentError positive_number(NaN, "tolerance")
    @test_throws ArgumentError positive_number(Inf, "tolerance")
    @test_throws ArgumentError positive_number(false, "tolerance")
    @test_throws ArgumentError safe_name("../escape")
    @test_throws ArgumentError safe_name("a/b")
    @test safe_name("jj_ladder-16") == "jj_ladder-16"
    @test_throws ArgumentError validate_solution(merge(solution, (axis=[0.0, 0.0],)))
    @test_throws ArgumentError validate_solution(merge(solution, (names=[""],)))
    @test_throws ArgumentError validate_solution(merge(solution, (atol=[0.0],)))
    @test_throws ArgumentError periodic_waveform(fixture_solution([0.5]; coefficients=[1 + 0im]))
    @test_throws ArgumentError periodic_waveform(solution; samples=2)
    @test_throws DimensionMismatch read_solution(merge(encoded, Dict("imag" => [[0.0]])))
    @test solution_error(solution, solution, "hb") == 0
    @test solution_error(solution, solution, "ac") == 0
    @test_throws ArgumentError solution_error(solution, solution, "td")
    @test_throws ArgumentError solution_error(solution, merge(solution, (names=["other"],)), "hb")

    fine = fixture_solution([0.0, 1.0, 3.0]; coefficients=[0.1 + 0im, 0.2 + 0.1im, 1e-3 + 0im])
    @test solution_error(solution, fine, "hb") > 1
    @test !reference_confidence(solution, fine, fine, "hb")["passed"]
    identical_fine = fixture_solution([0.0, 1.0, 3.0];
        coefficients=[0.1 + 0im, 0.2 + 0.1im, 0 + 0im])
    @test reference_confidence(solution, identical_fine, identical_fine, "hb")["passed"]
    @test_throws ArgumentError solution_error(fine, solution, "hb")

    cold = Dict{String,Any}("protocol_version" => 1, "status" => "ok", "mode" => "cold",
        "analysis_invocations" => 1, "solution" => encoded, "audit" => Dict("passed" => true),
        "warnings" => String[], "preparation_seconds" => 0.1, "solve_seconds" => 0.2,
        "end_to_end_seconds" => 0.3)
    @test valid_worker_result(cold; mode="cold")
    @test_throws ArgumentError valid_worker_result(merge(cold, Dict("protocol_version" => true)); mode="cold")
    @test_throws ArgumentError valid_worker_result(merge(cold, Dict("analysis_invocations" => true)); mode="cold")
    @test_throws ArgumentError valid_worker_result(merge(cold, Dict("analysis_invocations" => 2)); mode="cold")
    @test_throws ArgumentError valid_worker_result(merge(cold, Dict("warm_samples" => [])); mode="cold")
    @test_throws ArgumentError valid_worker_result(merge(cold, Dict("solve_seconds" => 0)); mode="cold")
    @test !valid_worker_result(merge(cold, Dict("warnings" => ["not converged"])); mode="cold")
    @test !valid_worker_result(merge(cold, Dict("audit" => Dict("passed" => false))); mode="cold")
    warm = merge(cold, Dict("mode" => "warm", "analysis_invocations" => 3,
        "warm_samples" => [Dict("preparation_seconds" => 0.1, "solve_seconds" => 0.2,
            "end_to_end_seconds" => 0.3)]))
    @test valid_worker_result(warm; mode="warm")
    @test_throws ArgumentError valid_worker_result(merge(warm, Dict("analysis_invocations" => 1)); mode="warm")

    good = Dict{String,Any}("backend" => "circuitdynamics", "passed" => true, "warm_seconds" => 0.2,
        "normalized_error" => 0.5)
    bad = merge(good, Dict("passed" => false, "warm_seconds" => 0.001))
    other = merge(good, Dict("backend" => "josephson", "warm_seconds" => 0.4))
    @test fastest_accepted([bad, good]) === good
    @test isnothing(fastest_accepted([bad]))
    confidence = Dict("kind" => "independent_analytic", "passed" => true)
    row = comparison_row("rlc", "ac", [bad, good, other], confidence)
    @test row["speed_ratio_josephson_over_circuitdynamics"] == 2
    @test row["status"] == "budget_matched"
    @test !haskey(comparison_row("rlc", "ac", [good, other],
        Dict("kind" => "unverified", "passed" => false)), "speed_ratio_josephson_over_circuitdynamics")
    @test engines_for("hb") == ENGINES
    @test engines_for("ac") == engines_for("dc") == BACKENDS
    @test :circuitdynamics_josephson in ENGINES && !(:circuitdynamics_josephson in BACKENDS)
    third = merge(good, Dict("backend" => "circuitdynamics_josephson", "warm_seconds" => 0.8,
        "cold_first_call_seconds" => 3.0))
    hb = comparison_row("ladder", "hb", [good, other, third], confidence)
    @test hb["status"] == "budget_matched"
    @test hb["circuitdynamics_josephson_warm_seconds"] == 0.8
    @test hb["speed_ratio_josephson_over_circuitdynamics_josephson"] == 0.5
    @test hb["speed_ratio_circuitdynamics_josephson_over_circuitdynamics"] == 4
    @test hb["circuitdynamics_josephson_cold_first_call_seconds"] == 3
    @test "circuitdynamics_josephson_cold_first_call_seconds" in REPORT_COLUMNS
    # The third engine never enters AC/DC rows, and its absence does not block a ratio.
    @test !haskey(comparison_row("rlc", "ac", [good, other, third], confidence),
        "circuitdynamics_josephson_warm_seconds")
    partial = comparison_row("ladder", "hb", [good, other, merge(third, Dict("passed" => false))], confidence)
    @test partial["status"] == "budget_matched"
    @test !haskey(partial, "speed_ratio_josephson_over_circuitdynamics_josephson")
    @test comparison_row("ladder", "hb", [good, other, third], confidence;
        smoke=true)["circuitdynamics_josephson_normalized_error"] == 0.5
    @test length(unique(REPORT_COLUMNS)) == length(REPORT_COLUMNS)
    @test occursin("#16a34a", timing_svg([hb]))
    smoke = comparison_row("rlc", "ac", [good, other], confidence; smoke=true)
    @test smoke["status"] == "validation_only"
    @test !haskey(smoke, "circuitdynamics_warm_seconds")
    @test !haskey(smoke, "speed_ratio_josephson_over_circuitdynamics")
    @test !occursin("<svg", timing_svg([smoke]))

    mktempdir() do directory
        write_reports(directory, [row, merge(smoke, Dict("case" => "<script>&bad"))],
            Dict("mode" => "smoke", "source_revision" => "abc123"))
        html = read(joinpath(directory, "report.html"), String)
        @test occursin("&lt;script&gt;&amp;bad", html)
        @test !occursin("<script>", html)
        @test occursin("<svg", html)
        @test occursin("2", read(joinpath(directory, "report.csv"), String))
        write_csv(joinpath(directory, "quotes.csv"), [Dict("case" => "a,\"b")]; columns=["case"])
        @test occursin("\"a,\"\"b\"", read(joinpath(directory, "quotes.csv"), String))
    end
end
