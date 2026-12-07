using Test
using LinearAlgebra
using CircuitDynamics

include(joinpath(@__DIR__,"..","examples","telegraph_ladder.jl"))
const TelegraphExample = TelegraphLadderExample

@testset "100-section LC transmission-line netlist" begin
    line = TelegraphExample.LineParameters()
    @test TelegraphExample.line_impedance(line) ≈ 50
    @test TelegraphExample.line_delay(line) ≈ 10e-9
    @test TelegraphExample.line_velocity(line) ≈ 2e8
    text = TelegraphExample.ladder_text(line)
    netlist = parse_netlist(text)
    inductors = filter(e -> e.kind == :L, netlist.elements)
    capacitors = filter(e -> e.kind == :C, netlist.elements)
    @test length(inductors) == 100
    @test length(capacitors) == 101
    @test length(netlist.elements) == 204
    @test isempty(netlist.ports)
    @test sum(e.value for e in inductors) ≈ line.length*line.inductance_per_length
    @test sum(e.value for e in capacitors) ≈ line.length*line.capacitance_per_length
    @test first(capacitors).value ≈ 1e-12
    @test last(capacitors).value ≈ 1e-12
    @test all(e -> e.value ≈ 2e-12, capacitors[2:end-1])
    @test first(inductors).positive == "n0"
    @test last(inductors).negative == "n100"
    circuit = compile_netlist(netlist)
    @test size(circuit.K) == (203,203)
    @test maximum(abs,solve_dc(circuit).state) == 0
    dc_gain = node_voltage(solve_ac(circuit,Frequency([0])),"n100")
    @test only(dc_gain) ≈ line.load_resistance/(line.source_resistance+line.load_resistance)
    @test_throws ArgumentError TelegraphExample.ladder_text(line; sections=0)
    @test_throws ArgumentError TelegraphExample.ladder_text(line; sections=true)
    @test_throws ArgumentError TelegraphExample.ladder_text(line; sections=2.5)
    @test_throws ArgumentError TelegraphExample.LineParameters(; length=0)
    @test_throws ArgumentError TelegraphExample.LineParameters(; source_resistance=-1)
    @test_throws ArgumentError TelegraphExample.LineParameters(; capacitance_per_length=Inf)
end

@testset "Independent continuum characteristics satisfy the telegraph PDE" begin
    line = TelegraphExample.LineParameters()
    pulse = TelegraphExample.RaisedCosinePulse()
    state(x,t) = TelegraphExample.telegraph_state(line,pulse,x,t)
    @test pulse(0) == pulse(-1e-9) == pulse(2e-9) == pulse(10e-9) == 0
    @test pulse(6e-9) ≈ 1
    @test state(0,0).voltage == state(line.length,0).current == 0
    times = collect(range(0,70e-9; length=301))
    input = state.(0.0,times)
    output = state.(line.length,times)
    @test maximum(abs.([s.voltage+line.source_resistance*s.current-pulse(t)
        for (s,t) in zip(input,times)])) < 1e-14
    @test maximum(abs.([s.voltage-line.load_resistance*s.current for s in output])) < 1e-14
    @test all(t -> state(line.length,t).voltage == 0, times[times .< 12e-9])
    ratio = TelegraphExample.source_reflection(line)*TelegraphExample.load_reflection(line)
    @test ratio ≈ -1/9
    @test state(line.length,16e-9).voltage ≈ 8/9
    @test state(line.length,36e-9).voltage ≈ -8/81
    @test state(line.length,56e-9).voltage ≈ 8/729
    dx,dt = 1e-5,1e-14
    for (x,t) in ((0.4,7e-9),(1.0,18e-9),(1.6,33e-9),(0.7,28e-9))
        dv_dx = (state(x+dx,t).voltage-state(x-dx,t).voltage)/(2dx)
        di_dt = (state(x,t+dt).current-state(x,t-dt).current)/(2dt)
        di_dx = (state(x+dx,t).current-state(x-dx,t).current)/(2dx)
        dv_dt = (state(x,t+dt).voltage-state(x,t-dt).voltage)/(2dt)
        @test dv_dx ≈ -line.inductance_per_length*di_dt rtol=2e-7 atol=1e-9
        @test di_dx ≈ -line.capacitance_per_length*dv_dt rtol=2e-7 atol=1e-10
    end
    matched = TelegraphExample.LineParameters(; source_resistance=50,load_resistance=50)
    for t in (0.0,13e-9,16e-9,33e-9)
        reference = 0.5pulse(t-TelegraphExample.line_delay(matched))
        @test TelegraphExample.telegraph_state(matched,pulse,matched.length,t).voltage ≈ reference
    end
    for f in (0.0,1e6,123e6,400e6)
        s = 2pi*im*f
        tau,z = TelegraphExample.line_delay(line),TelegraphExample.line_impedance(line)
        abcd_transfer = 1/(cosh(s*tau)+z/line.load_resistance*sinh(s*tau)+
            line.source_resistance/z*sinh(s*tau)+
            line.source_resistance/line.load_resistance*cosh(s*tau))
        @test TelegraphExample.telegraph_transfer(line,line.length,f) ≈ abcd_transfer
        @test TelegraphExample.telegraph_transfer(matched,matched.length,f) ≈
              0.5exp(-s*TelegraphExample.line_delay(matched))
    end
    @test_throws ArgumentError state(-1,1e-9)
    @test_throws ArgumentError state(1,-1e-9)
    @test_throws ArgumentError state(1,Inf)
    @test_throws ArgumentError TelegraphExample.telegraph_transfer(line,3,1)
    @test_throws ArgumentError TelegraphExample.telegraph_transfer(line,1,-1)
    @test_throws ArgumentError TelegraphExample.RaisedCosinePulse(; width=0)
    @test_throws ArgumentError TelegraphExample.RaisedCosinePulse(; delay=-1)
    @test_throws ArgumentError pulse(NaN)
end

@testset "Exact periodic source coefficients and characteristic boundaries" begin
    line = TelegraphExample.LineParameters()
    pulse = TelegraphExample.RaisedCosinePulse()
    period = 40e-9
    coefficients = TelegraphExample.pulse_coefficients(pulse,period,64)
    @test coefficients[1] ≈ 0.1
    @test isreal(coefficients[1])
    count = 16384
    times = collect(0:count-1) .* (period/count)
    for k in (0,1,5,10,17,64)
        numerical = sum(pulse.(times) .* cis.(-2pi*k .* times ./ period))/count
        @test coefficients[k+1] ≈ numerical atol=1e-10
    end
    state(x,t) = TelegraphExample.periodic_telegraph_state(line,pulse,period,x,t)
    for t in (0.0,6e-9,16e-9,26e-9,36e-9)
        input,load = state(0.0,t),state(line.length,t)
        @test input.voltage+line.source_resistance*input.current ≈ pulse(t) atol=1e-12
        @test load.voltage ≈ line.load_resistance*load.current atol=1e-12
        @test state(line.length,t+period).voltage ≈ load.voltage atol=1e-12
    end
    @test state(line.length,16e-9).voltage ≈ (8/9)/(1-1/81)
    @test state(line.length,36e-9).voltage ≈ (-8/81)/(1-1/81)
    @test_throws ArgumentError TelegraphExample.pulse_coefficients(pulse,8e-9,10)
    @test_throws ArgumentError TelegraphExample.pulse_coefficients(pulse,period,-1)
    @test_throws ArgumentError TelegraphExample.periodic_telegraph_state(line,pulse,period,0,Inf)
end

@testset "100-section netlist vs continuum pulse and frequency response" begin
    previous_threads = BLAS.get_num_threads()
    try
        BLAS.set_num_threads(1)
        mktempdir() do output
            data = TelegraphExample.main(; output)
            @test data.sections == 100
            @test maximum(data.errors) < 0.005
            @test maximum(data.fine_errors) < 0.005
            @test data.time_step_error < 0.0002
            @test data.time_step_error < 0.1maximum(data.fine_errors)
            @test data.meshes == [25,50,100]
            @test data.mesh_errors[2] < data.mesh_errors[1]/2.4
            @test data.mesh_errors[3] < data.mesh_errors[2]/2.4
            @test data.energy_defect < 1e-9
            @test data.pulse_band_fd_error < 0.003
            @test maximum(data.relative_fd_error) < 0.07
            @test data.ladder_gain[1] ≈ data.continuum_gain[1] ≈ 0.8
            @test data.trace.sources["vdrive"] ≈ data.pulse.(data.trace.time)
            @test maximum(abs,node_voltage(data.trace,"source")-
                node_voltage(data.trace,"n0")-
                data.line.source_resistance .* branch_current(data.trace,"rsource")) < 1e-12
            @test branch_current(data.trace,"rload") ≈ node_voltage(data.trace,"n100") ./ data.line.load_resistance
            p = data.periodic
            @test p.hb.converged
            @test p.harmonics == 64
            @test p.hb.voltage[1,:] ≈ node_voltage(p.fd,p.load_node) atol=1e-13
            @test p.hb_fd_error < 1e-12
            @test p.hb_pde_error < 0.005
            @test p.td_pde_error < 0.005
            @test p.hb_td_error < 0.001
            @test p.truncation_error < 0.0006
            @test p.settling_error < 1e-5
            counts = [32,64,128]
            truncation_errors = map(counts) do count
                coefficients = TelegraphExample.pulse_coefficients(data.pulse,p.period,count)
                coefficients .*= TelegraphExample.telegraph_transfer.(Ref(data.line),data.line.length,(0:count)./p.period)
                waveform = vec(hb_waveform(reshape(coefficients,1,:),1/p.period,p.time))
                maximum(abs,waveform-p.continuum)
            end
            @test truncation_errors[2] < truncation_errors[1]/2
            @test truncation_errors[3] < truncation_errors[2]/2
            for name in ("telegraph_ladder_responses.svg","telegraph_ladder_validation.svg","telegraph_ladder_periodic.svg")
                svg = read(joinpath(output,name),String)
                @test startswith(svg,"<svg")
                @test occursin("Telegraph PDE",svg)
                @test occursin("N=100",svg)
                @test !occursin(r"NaN|Inf",svg)
            end
            html = read(joinpath(output,"telegraph_ladder_comparison.html"),String)
            @test occursin("analytic method-of-characteristics",html)
            @test occursin("without hidden port loading",html)
            @test occursin("GammaS*GammaL",html)
            @test occursin("64 positive harmonics plus DC",html)
            @test occursin("No nonlinear devices",html)
            netlist = read_netlist(joinpath(output,"telegraph_ladder_100.cir"))
            @test count(e -> e.kind == :L,netlist.elements) == 100
            @test compile_netlist(netlist).E ≈ data.trace.circuit.E
            @test compile_netlist(netlist).K ≈ data.trace.circuit.K
        end
    finally
        BLAS.set_num_threads(previous_threads)
    end
end
