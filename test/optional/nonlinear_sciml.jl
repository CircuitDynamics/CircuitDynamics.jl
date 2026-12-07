using Test, LinearAlgebra, SparseArrays, CircuitDynamics
using SciMLBase, OrdinaryDiffEqRosenbrock, OrdinaryDiffEqBDF

@test Base.get_extension(CircuitDynamics, :CircuitDynamicsSciMLBaseExt) !== nothing

function sciml_diode(text)
    registry = load_nonlinear_catalog()
    model = instantiate_model(registry, "nonlinear.diode", "xd"; parameters=Dict(
        "saturation_current" => 1e-6, "thermal_voltage" => 0.1, "capacitance" => 1e-6,
        "transit_time" => 1e-4), ports=Dict("branch" => ("a", "0")))
    return compile_models(ModelAssembly(registry, parse_netlist(text); instances=[model]))
end

@testset "SciML backend for compiled nonlinear circuits" begin
    c = sciml_diode("V1 s 0 DC 0.2\nR1 s a 100\nL1 a b 1e-2\nR2 b 0 50")
    f = 1000.0
    law = SinusoidalSource(0.3, f; offset=0.2)
    times = collect(range(0, 3e-3; length=301))
    td = solve_transient(c, times; waveforms=Dict("v1" => law), maxstep=1 / (2000f), reltol=1e-7, abstol=1e-12)
    model = sciml_circuit(c, (0.0, 3e-3); waveforms=Dict("v1" => law))
    n, r = length(c.unknown_names), size(c.differential, 1)
    @test model isa SciMLNonlinearCircuit
    @test length(model.initial) == n + r
    @test model.mass == vcat(zeros(n), ones(r))
    @test model.jac_prototype isa SparseMatrixCSC
    @test model.initial[1:n] ≈ solve_dc(c; sources=Dict("v1" => law(0.0))).state

    # Analytic sparse Jacobian matches finite differences of the right-hand side.
    ext = Base.get_extension(CircuitDynamics, :CircuitDynamicsSciMLBaseExt)
    u = model.initial .+ 1e-3 .* sin.(1:length(model.initial))
    J = copy(model.jac_prototype)
    ext.nonlinear_jac!(J, u, model, 1.1e-4)
    g0, g1 = similar(u), similar(u)
    ext.nonlinear_rhs!(g0, u, model, 1.1e-4)
    fd = zeros(length(u), length(u))
    for k in eachindex(u)
        step = 1e-7 * max(1, abs(u[k]))
        up = copy(u); up[k] += step
        ext.nonlinear_rhs!(g1, up, model, 1.1e-4)
        fd[:, k] = (g1 - g0) / step
    end
    @test norm(Matrix(J) - fd, Inf) <= 1e-6 * norm(fd, Inf)
    dT, gp, gm = similar(u), similar(u), similar(u)
    ext.nonlinear_tgrad!(dT, u, model, 1.1e-4)
    ext.nonlinear_rhs!(gp, u, model, 1.1e-4 + 1e-9); ext.nonlinear_rhs!(gm, u, model, 1.1e-4 - 1e-9)
    @test dT ≈ (gp - gm) / 2e-9 rtol=1e-5

    ode = sciml_problem(model)
    @test ode isa SciMLBase.ODEProblem
    rodas = SciMLBase.solve(ode, Rodas5P(); saveat=times, reltol=1e-10, abstol=1e-12)
    @test SciMLBase.successful_retcode(rodas)
    result = sciml_state(model, rodas)
    @test result isa SciMLNonlinearResult
    @test maximum(abs, node_voltage(result, "a") - node_voltage(td, "a")) < 2e-5
    dae = sciml_problem(model; form=:dae)
    @test dae isa SciMLBase.DAEProblem
    bdf = SciMLBase.solve(dae, DFBDF(); saveat=times, reltol=1e-10, abstol=1e-12)
    @test SciMLBase.successful_retcode(bdf)
    @test maximum(abs, node_voltage(sciml_state(model, bdf), "a") - node_voltage(result, "a")) < 1e-6
    fbdf = SciMLBase.solve(ode, FBDF(); saveat=times, reltol=1e-10, abstol=1e-12)
    @test maximum(abs, node_voltage(sciml_state(model, fbdf), "a") - node_voltage(result, "a")) < 1e-6
    # Charges satisfy y = D q(x) along the solution.
    ev = NonlinearEvaluator(c)
    @test maximum(j -> norm(result.charge[:, j] - c.differential * evaluate!(ev, result.state[:, j]).q, Inf),
        axes(result.state, 2)) < 1e-9

    @test sciml_state(model, model.initial).state[:, 1] == model.initial[1:n]
    @test_throws ArgumentError sciml_problem(model; form=:invalid)
    @test_throws ArgumentError sciml_problem(model; callback=identity)
    @test_throws ArgumentError sciml_state(model, "bad")
    @test_throws ArgumentError sciml_circuit(c, (1.0, 0.0))
    @test_throws ArgumentError sciml_circuit(c, (0.0, 1.0); waveforms=Dict("v1" => law), initial=zeros(n))
    @test_throws ArgumentError sciml_circuit(c, (0.0, 1.0); unknown_option=1)
    other = sciml_circuit(c, (0.0, 3e-3); waveforms=Dict("v1" => law))
    @test_throws ArgumentError sciml_state(other, rodas)
end
