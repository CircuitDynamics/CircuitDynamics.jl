using Test
using TOML

if !isdefined(@__MODULE__, :LTspiceScalarReferences)
    include(joinpath(@__DIR__,"scalar_reference.jl"))
end
using .LTspiceScalarReferences

@testset "Package-independent scalar RK4" begin
    @test !isdefined(LTspiceScalarReferences,:CircuitDynamics)
    @test !isdefined(LTspiceScalarReferences,:solve_transient)
    times = collect(range(0,1;length=17))
    values = scalar_rk4_trace((v,t)->-v,times;initial=1.0,maxstep=1/64)
    @test maximum(abs,values-exp.(-times))<1e-8
    @test first(values)==1.0
    @test_throws ArgumentError scalar_rk4_trace((v,t)->v,[0.0,0.0];maxstep=0.1)
    @test_throws ArgumentError scalar_rk4_trace((v,t)->v,[0.0,1.0];maxstep=0.0)
    @test_throws ArgumentError scalar_rk4_trace((v,t)->Inf,[0.0,1.0];maxstep=0.1)
end

using CircuitDynamics
if !isdefined(@__MODULE__, :LTspiceBenchmarkRunner)
    include(joinpath(@__DIR__,"run.jl"))
end
using .LTspiceBenchmarkCases
using .LTspiceBenchmarkRunner

function scalar_reference_csv(path)
    rows = readlines(path)
    @test first(rows)=="time_s,a"
    values = reduce(hcat,[parse.(Float64,split(row,',')) for row in rows[2:end]])
    return values[1,:],reshape(values[2,:],1,:)
end

@testset "Independent nonlinear reference convergence and baseline physics" begin
    cases = benchmark_cases()
    @test count(case.independent_reference!==nothing for case in values(cases))==2
    fixtures = Dict(fixture.name=>fixture for fixture in CircuitBenchmarkFixtures.circuit_fixtures())
    names = ("nonlinear_capacitor","diode_diffusion")
    exports = Dict{String,BenchmarkCase}()
    for name in names
        case = cases[name]
        exports[name] = BenchmarkCase(case.name,case.cir,
            () -> error("independent catalog export must not invoke a builder"),
            case.probes,case.analyses,case.tolerances;metadata=case.metadata,
            reference=case.reference,independent_reference=case.independent_reference)
        p = fixtures[name].parameters
        laws = scalar_voltage_laws(name,p)
        voltage,step = 0.13,1e-6
        derivative = (laws.charge(voltage+step)-laws.charge(voltage-step))/(2step)
        @test derivative≈laws.differential_capacitance(voltage) rtol=1e-8
        @test laws.charge(0.0)==0.0
        @test laws.current(0.0)==0.0
        @test scalar_voltage_rhs(name,p)(0.0,0.0)≈
            (p.bias+p.amplitude)/(p.resistance*laws.differential_capacitance(0.0))
    end
    p = fixtures["nonlinear_capacitor"].parameters
    @test_throws ErrorException converged_scalar_reference("nonlinear_capacitor",p,
        case_metadata(cases["nonlinear_capacitor"])["time_s"];
        coarse_subdivisions=16,max_pairs=1,gate=1e-12)
    output = joinpath(@__DIR__,".scalar-reference-$(getpid())")
    try
        write_catalog(output;cases=exports)
        catalog = TOML.parsefile(joinpath(output,"catalog.toml"))["cases"]
        for metadata in catalog
            name = metadata["name"]
            case = cases[name]
            grid = metadata["time_s"]
            reference = metadata["independent_waveforms"]["td"]
            @test !haskey(metadata["analytic_waveforms"],"td")
            @test reference["method"]=="independent_scalar_rk4"
            @test reference["coarse_maxstep"]<=1/(2048*fixtures[name].parameters.f0)
            @test reference["fine_maxstep"]==reference["coarse_maxstep"]/2
            @test reference["settings"]["initial_voltage"]==0.0
            coarse_grid,coarse = scalar_reference_csv(joinpath(output,reference["waveform"]))
            fine_grid,fine = scalar_reference_csv(joinpath(output,reference["finer_waveform"]))
            @test coarse_grid==fine_grid==grid
            @test size(coarse)==size(fine)==(1,193)
            @test coarse[1]==fine[1]==0.0
            difference = abs.(fine-coarse)
            @test maximum(difference)>0
            atol,reltol = (metadata["tolerances"][key] for key in ("error_atol","error_reltol"))
            bound = 4 .* difference .+ 16eps(Float64) .* max.(atol,abs.(fine))
            normalized = maximum(bound ./ (atol .+ reltol .* abs.(fine)))
            @test normalized<=0.01
            @test normalized==reference["settings"]["max_normalized_uncertainty"]
            built = build_case(case)
            controls = LTspiceBenchmarkRunner.request_controls(Dict("profile"=>"reference",
                "maxstep"=>reference["fine_maxstep"]),case,:td,built.circuit)
            result = run_analysis(built,:td,grid,controls)
            observed = LTspiceBenchmarkRunner.probe_values(result,case.probes,:td,grid)
            physical_error = maximum(abs,observed-fine)
            @test physical_error<case.tolerances["td"]
            @test physical_error<1e-7
            println(name,": RK4 normalized uncertainty=",normalized,
                ", coarse/fine difference=",maximum(difference),
                " V, baseline MNA difference=",physical_error," V")
        end
    finally
        isdir(output) && rm(output;recursive=true,force=true)
    end
end
