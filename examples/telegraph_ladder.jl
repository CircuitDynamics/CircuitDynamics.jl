module TelegraphLadderExample

using CircuitDynamics
using LinearAlgebra
using Printf

include("netlist_resonator_plots.jl")
const Plot = NetlistResonatorPlots

function positive_real(value, label)
    value isa Real && !(value isa Bool) ||
        throw(ArgumentError("$label must be real"))
    number = Float64(value)
    isfinite(number) && number > 0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return number
end

"""Lossless uniform line with L'/C' in H/m and F/m, and resistive end conditions."""
struct LineParameters
    length::Float64
    inductance_per_length::Float64
    capacitance_per_length::Float64
    source_resistance::Float64
    load_resistance::Float64
    function LineParameters(; length=2.0, inductance_per_length=250e-9,
                            capacitance_per_length=100e-12,
                            source_resistance=25.0, load_resistance=100.0)
        values = positive_real.((length, inductance_per_length, capacitance_per_length,
                                 source_resistance, load_resistance),
                                ("length", "L per length", "C per length",
                                 "source resistance", "load resistance"))
        line = new(values...)
        positive_real(line.length * sqrt(line.inductance_per_length * line.capacitance_per_length),
                      "propagation delay")
        positive_real(sqrt(line.inductance_per_length / line.capacitance_per_length),
                      "characteristic impedance")
        return line
    end
end

line_impedance(line) = sqrt(line.inductance_per_length / line.capacitance_per_length)
line_delay(line) = line.length * sqrt(line.inductance_per_length * line.capacitance_per_length)
line_velocity(line) = line.length / line_delay(line)
source_reflection(line) = (line.source_resistance - line_impedance(line)) /
                          (line.source_resistance + line_impedance(line))
load_reflection(line) = (line.load_resistance - line_impedance(line)) /
                        (line.load_resistance + line_impedance(line))
launch_factor(line) = line_impedance(line) / (line.source_resistance + line_impedance(line))

"""Compact, smooth-edged 1-V source pulse; zero outside delay...delay+width."""
struct RaisedCosinePulse
    amplitude::Float64
    delay::Float64
    width::Float64
    function RaisedCosinePulse(; amplitude=1.0, delay=2e-9, width=8e-9)
        amplitude isa Real && !(amplitude isa Bool) && isfinite(amplitude) ||
            throw(ArgumentError("pulse amplitude must be finite and real"))
        delay isa Real && !(delay isa Bool) && isfinite(delay) && delay >= 0 ||
            throw(ArgumentError("pulse delay must be finite and nonnegative"))
        duration = positive_real(width, "pulse width")
        peak = Float64(amplitude)
        isfinite(peak) || throw(ArgumentError("pulse amplitude is outside Float64 range"))
        offset = Float64(delay)
        isfinite(offset+duration) && offset+duration > offset ||
            throw(ArgumentError("pulse endpoints must be finite and distinct"))
        new(peak, offset, duration)
    end
end

function (pulse::RaisedCosinePulse)(time::Real)
    isfinite(time) || throw(ArgumentError("pulse time must be finite"))
    phase = (time-pulse.delay)/pulse.width
    return 0 < phase < 1 ? pulse.amplitude * sinpi(phase)^2 : 0.0
end

function sections_count(sections)
    sections isa Integer && !(sections isa Bool) && 1 <= sections <= 10_000 ||
        throw(ArgumentError("sections must be an integer from 1 to 10000"))
    return Int(sections)
end

"""N symmetric pi cells: N series inductors and N+1 shunt capacitors.
Adjacent half-capacitors merge; both physical endpoints retain Ccell/2."""
function ladder_text(line::LineParameters; sections=100)
    n = sections_count(sections)
    dx = line.length/n
    inductance = line.inductance_per_length*dx
    capacitance = line.capacitance_per_length*dx
    io = IOBuffer()
    println(io, "* $n-section lossless LC approximation to the telegrapher equations")
    println(io, "* Pulse is applied by the example's explicit waveform override.")
    println(io, ".title LC telegraph ladder N=$n")
    println(io, "Vdrive source 0 DC 0 AC 1")
    @printf(io, "Rsource source n0 %.17g\n", line.source_resistance)
    @printf(io, "C0 n0 0 %.17g\n", capacitance/2)
    for k in 1:n
        @printf(io, "L%d n%d n%d %.17g\n", k, k-1, k, inductance)
        @printf(io, "C%d n%d 0 %.17g\n", k, k, k == n ? capacitance/2 : capacitance)
    end
    @printf(io, "Rload n%d 0 %.17g\n", n, line.load_resistance)
    println(io, ".end")
    return String(take!(io))
end

function position_delay(line, position)
    position isa Real && isfinite(position) && 0 <= position <= line.length ||
        throw(ArgumentError("line position must lie within 0...length"))
    return Float64(position) / line_velocity(line)
end

"""Exact method-of-characteristics solution with a causal source and zero
initial line energy. Finite observation time needs only finitely many echoes;
no ladder state, FFT or numerical PDE grid is used."""
function telegraph_state(line::LineParameters, pulse::RaisedCosinePulse, position, time)
    time isa Real && isfinite(time) && time >= 0 ||
        throw(ArgumentError("telegraph observation time must be finite and nonnegative"))
    travel = position_delay(line, position)
    tau, z = line_delay(line), line_impedance(line)
    gamma_s, gamma_l = source_reflection(line), load_reflection(line)
    echo_count = Float64(time)/(2tau)
    isfinite(echo_count) && echo_count <= 1_000_000 ||
        throw(ArgumentError("observation requires too many characteristic echoes"))
    last_echo = floor(Int, echo_count)
    forward, backward = 0.0, 0.0
    coefficient = launch_factor(line)
    for echo in 0:last_echo
        forward += coefficient * pulse(time-travel-2echo*tau)
        backward += gamma_l * coefficient * pulse(time-(2tau-travel)-2echo*tau)
        coefficient *= gamma_s*gamma_l
    end
    return (; voltage=forward+backward, current=(forward-backward)/z)
end

"""Exact continuum voltage/source transfer from the same characteristic solution."""
function telegraph_transfer(line::LineParameters, position, frequency)
    frequency isa Real && isfinite(frequency) && frequency >= 0 ||
        throw(ArgumentError("frequency must be finite and nonnegative"))
    travel = position_delay(line, position)
    s = 2pi*im*frequency
    tau = line_delay(line)
    numerator = exp(-s*travel) + load_reflection(line)*exp(-s*(2tau-travel))
    denominator = 1-source_reflection(line)*load_reflection(line)*exp(-2s*tau)
    return launch_factor(line)*numerator/denominator
end

function pulse_coefficients(pulse::RaisedCosinePulse, period, harmonics)
    duration = positive_real(period,"pulse period")
    duration > pulse.delay+pulse.width ||
        throw(ArgumentError("period must exceed the delayed pulse duration"))
    harmonics isa Integer && !(harmonics isa Bool) && 0 <= harmonics <= 256 ||
        throw(ArgumentError("harmonics must be an integer from zero to 256"))
    return ComplexF64[pulse.amplitude*pulse.width/duration *
        (0.5sinc(k*pulse.width/duration) +
         0.25(sinc(k*pulse.width/duration-1)+sinc(k*pulse.width/duration+1))) *
        cis(-2pi*k*(pulse.delay+pulse.width/2)/duration) for k in 0:harmonics]
end

"""Steady periodic characteristic solution, including echoes from the infinite
past. Termination uses an explicit geometric bound on the omitted voltage."""
function periodic_telegraph_state(line, pulse, period, position, time; atol=1e-13)
    duration = positive_real(period,"pulse period")
    duration > pulse.delay+pulse.width || throw(ArgumentError("period must contain the delayed pulse"))
    tolerance = positive_real(atol,"characteristic tail tolerance")
    time isa Real && isfinite(time) || throw(ArgumentError("periodic observation time must be finite and real"))
    travel = position_delay(line,position)
    tau,z = line_delay(line),line_impedance(line)
    gamma_l = load_reflection(line)
    ratio = source_reflection(line)*gamma_l
    forward,backward = 0.0,0.0
    coefficient = launch_factor(line)
    for echo in 0:100_000
        forward += coefficient*pulse(mod(time-travel-2echo*tau,duration))
        backward += gamma_l*coefficient*pulse(mod(time-(2tau-travel)-2echo*tau,duration))
        coefficient *= ratio
        tail_bound = abs(coefficient*pulse.amplitude)*(1+abs(gamma_l))/(1-abs(ratio))
        tail_bound <= tolerance && return (; voltage=forward+backward,current=(forward-backward)/z)
    end
    throw(ArgumentError("periodic characteristic sum exceeded its echo limit"))
end

function periodic_comparison(line,pulse,circuit; dt=ldexp(1.0,-36),period=40e-9,harmonics=64,periods=6)
    coefficients = pulse_coefficients(pulse,period,harmonics)
    dt = positive_real(dt,"periodic time step")
    period/dt <= 100_000 || throw(ArgumentError("periodic comparison requested too many saved times"))
    periods isa Integer && !(periods isa Bool) && periods >= 2 ||
        throw(ArgumentError("settling periods must be an integer at least two"))
    f0 = 1/period
    load_node = only(filter(e -> e.name == "rload",circuit.netlist.elements)).positive
    source_spectra = Dict("vdrive"=>coefficients)
    fd = solve_harmonics(circuit,f0,harmonics; source_spectra)
    hb = solve_hb(HBProblem(f0,harmonics,circuit; nodes=[load_node],source_spectra);
        atol=1e-14,rtol=1e-12)
    hb.converged || error("periodic ladder HB solve did not converge")
    continuum_coefficients = coefficients .* telegraph_transfer.(Ref(line),line.length,(0:harmonics).*f0)
    phase = collect(0:floor(Int,period/dt)) .* dt
    phase = phase[phase .< period]
    times = sort!(unique(vcat(0.0,phase .+ (periods-2)*period,phase .+ (periods-1)*period)))
    breakpoints = [cycle*period+corner for cycle in 0:periods-1
        for corner in (pulse.delay,pulse.delay+pulse.width)]
    trace = solve_transient(circuit,times; initial=Dict(),breakpoints,maxstep=dt,
        waveforms=Dict("vdrive"=>t -> pulse(mod(t,period))))
    window = (length(trace.time)-length(phase)+1):length(trace.time)
    preceding = (first(window)-length(phase)):(first(window)-1)
    time = phase
    td_voltage = node_voltage(trace,load_node)[window]
    hb_voltage = vec(hb_waveform(hb,time))
    fd_voltage = vec(hb_waveform(reshape(node_voltage(fd,load_node),1,:),f0,time))
    continuum = [periodic_telegraph_state(line,pulse,period,line.length,t).voltage for t in time]
    continuum_truncated = vec(hb_waveform(reshape(continuum_coefficients,1,:),f0,time))
    peak = maximum(abs,continuum)
    peak > 0 || throw(ArgumentError("periodic comparison needs a nonzero continuum response"))
    return (; period,harmonics,periods,time,load_node,coefficients,hb,fd,continuum_coefficients,
        td_voltage,hb_voltage,fd_voltage,continuum,continuum_truncated,
        settling_error=maximum(abs,td_voltage-node_voltage(trace,load_node)[preceding])/peak,
        hb_fd_error=maximum(abs,hb_voltage-fd_voltage)/peak,
        hb_td_error=maximum(abs,hb_voltage-td_voltage)/peak,
        hb_pde_error=maximum(abs,hb_voltage-continuum)/peak,
        td_pde_error=maximum(abs,td_voltage-continuum)/peak,
        truncation_error=maximum(abs,continuum_truncated-continuum)/peak)
end

function ladder_run(line, pulse, times; sections=100, maxstep=nothing)
    circuit = compile_netlist(parse_netlist(ladder_text(line; sections)))
    return solve_transient(circuit, times; initial=Dict(),
        waveforms=Dict("vdrive"=>pulse), breakpoints=[pulse.delay, pulse.delay+pulse.width], maxstep)
end

function voltage_samples(trace, sections)
    iseven(sections) || throw(ArgumentError("midpoint comparison requires an even section count"))
    return reduce(vcat, transpose.([node_voltage(trace, "n$k") for k in (0, sections÷2, sections)]))
end

function continuum_samples(line, pulse, times)
    return [telegraph_state(line, pulse, position, time).voltage
            for position in (0.0, line.length/2, line.length), time in times]
end

function comparison_data(; sections=100, line=LineParameters(), pulse=RaisedCosinePulse(),
                         dt=ldexp(1.0,-36), stop=70e-9, frequency_points=201)
    n = sections_count(sections)
    iseven(n) || throw(ArgumentError("comparison needs an even section count"))
    step = positive_real(dt, "time step")
    horizon = positive_real(stop, "observation duration")
    pulse.delay+pulse.width <= horizon ||
        throw(ArgumentError("observation must contain the entire source pulse"))
    frequency_points isa Integer && !(frequency_points isa Bool) && frequency_points >= 2 ||
        throw(ArgumentError("frequency_points must be an integer at least two"))
    sample_count = horizon/step
    isfinite(sample_count) && sample_count <= 100_000 ||
        throw(ArgumentError("comparison requested too many saved times"))
    count = ceil(Int, sample_count)
    # Binary-exact spacing lets the dense solver reuse equal-step factorizations.
    times = collect(0:count) .* step
    trace = ladder_run(line, pulse, times; sections=n)
    refined = ladder_run(line, pulse, times; sections=n, maxstep=step/2)
    voltage = voltage_samples(trace, n)
    fine_voltage = voltage_samples(refined, n)
    continuum = continuum_samples(line, pulse, times)
    peak = maximum(abs, continuum)
    peak > 0 || throw(ArgumentError("comparison needs a nonzero observed response"))
    errors = vec(maximum(abs.(voltage-continuum); dims=2)) ./ peak
    fine_errors = vec(maximum(abs.(fine_voltage-continuum); dims=2)) ./ peak
    time_step_error = maximum(abs, voltage-fine_voltage)/peak
    meshes = [n÷4, n÷2, n]
    first(meshes) >= 1 || throw(ArgumentError("mesh comparison requires at least four sections"))
    mesh_errors = Float64[]
    for mesh in meshes
        mesh_trace = mesh == n ? refined : ladder_run(line, pulse, times; sections=mesh, maxstep=step/2)
        mesh_voltage = reduce(vcat, transpose.([node_voltage(mesh_trace, "n$k") for k in (0,mesh)]))
        push!(mesh_errors, maximum(abs, mesh_voltage-continuum[[1,3],:])/peak)
    end
    frequency = Frequency(range(0, 400e6; length=frequency_points))
    ac = solve_ac(trace.circuit, frequency)
    ladder_gain = node_voltage(ac, "n$n")
    continuum_gain = telegraph_transfer.(Ref(line), line.length, frequency.hz)
    relative_fd_error = abs.(ladder_gain-continuum_gain) ./ abs.(continuum_gain)
    pulse_band = frequency.hz .<= 1/pulse.width
    pulse_band_fd_error = maximum(relative_fd_error[pulse_band])
    energy_defect = maximum(abs, trace.energy_balance) / maximum(trace.stored_energy)
    return (; sections=n, line, pulse, dt=step, trace, refined, voltage, fine_voltage,
        continuum, errors, fine_errors, time_step_error, meshes, mesh_errors,
        frequency, ladder_gain, continuum_gain, relative_fd_error, pulse_band_fd_error, energy_defect, peak)
end

function response_plot(data)
    series, panel = Plot.series, Plot.panel
    time = data.trace.time .* 1e9
    colors = ("#2563eb", "#d97706", "#7c3aed")
    names = ("Input", "Midpoint", "Load")
    function overlay(row)
        return [series(time, data.continuum[row,:], "Telegraph PDE", "#15803d"),
                series(time, data.voltage[row,:], "LC ladder N=$(data.sections)", colors[row]; dashed=true)]
    end
    difference = (data.voltage-data.continuum) .* 1e3
    error_limit = max(0.01, 1.15maximum(abs, difference))
    panels = [
        panel(1, "Load pulse and repeated reflections", "Both models have the same source, load and initially unenergized line",
            overlay(3); position=(90,165,450,225), xlabel="Time (ns)", ylabel="Load voltage (V)",
            xlim=(0,last(time)), ylim=(-0.15,0.95)),
        panel(2, "Input voltage includes the returning wave", "Source resistance 25 Ohm; line impedance 50 Ohm; load 100 Ohm",
            overlay(1); position=(695,165,450,225), xlabel="Time (ns)", ylabel="Input voltage (V)",
            xlim=(0,last(time)), ylim=(-0.15,0.95)),
        panel(3, "Observe propagation at the line midpoint", "A separate exact characteristic evaluation at x = length / 2",
            overlay(2); position=(90,645,450,225), xlabel="Time (ns)", ylabel="Midpoint voltage (V)",
            xlim=(0,last(time)), ylim=(-0.15,0.95)),
        panel(4, "Amplify the finite-ladder discrepancy", "LC ladder minus continuum; voltage subtraction retains sign",
            [series(time, difference[k,:], names[k], colors[k]) for k in 1:3];
            position=(695,645,450,225), xlabel="Time (ns)", ylabel="Difference (mV)",
            xlim=(0,last(time)), ylim=(-error_limit,error_limit))
    ]
    footer = @sprintf("N=%d; one-way delay %.3f ns; dt %.3f ps; worst pulse mismatch %.4f%%; dt vs dt/2 change %.4f%%.",
        data.sections,line_delay(data.line)*1e9,data.dt*1e12,100maximum(data.errors),100data.time_step_error)
    return Plot.document("LC ladder vs exact telegrapher-equation solution", "Independent continuum reference; no ladder outputs enter the PDE solution",
        panels,footer; height=1030)
end

function validation_plot(data)
    series, panel = Plot.series, Plot.panel
    f = data.frequency.hz .* 1e-6
    phase_error = rad2deg.(angle.(data.ladder_gain ./ data.continuum_gain))
    phase_limit = max(0.1,1.1maximum(abs,phase_error))
    mesh_reference = data.mesh_errors[1] .* (data.meshes[1] ./ data.meshes).^2
    mesh_low = min(minimum(data.mesh_errors),minimum(mesh_reference))*0.7*100
    mesh_high = max(maximum(data.mesh_errors),maximum(mesh_reference))*1.4*100
    panels = [
        panel(1,"Frequency-domain load transfer","Magnitude relative to a unit source-voltage AC phasor",
            [series(f,abs.(data.continuum_gain),"Telegraph PDE","#15803d"),
             series(f,abs.(data.ladder_gain),"LC ladder N=$(data.sections)","#2563eb"; dashed=true)];
            position=(90,165,450,225),xlabel="Frequency (MHz)",ylabel="|Vload / Vsource|",
            xlim=(0,400),ylim=(0.7,1.03)),
        panel(2,"Finite sections introduce dispersion","Phase of ladder / exact transfer; no wrapped-phase subtraction",
            [series(f,phase_error,"Ladder minus PDE","#2563eb")];
            position=(695,165,450,225),xlabel="Frequency (MHz)",ylabel="Phase difference (degrees)",
            xlim=(0,400),ylim=(-phase_limit,phase_limit)),
        panel(3,"Spatial refinement improves the pulse match","Input/load boundary errors; all runs use the finer dt/2 integration",
            [series(Float64.(data.meshes),100 .* data.mesh_errors,"Measured","#2563eb"; style=:markers),
             series(Float64.(data.meshes),100 .* mesh_reference,"N^-2 reference","#64748b"; dashed=true)];
            position=(90,645,450,225),xlabel="LC sections N",ylabel="Peak-normalized error (%)",
            xlim=(0.8first(data.meshes),1.2last(data.meshes)),ylim=(mesh_low,mesh_high),
            xscale=:log,yscale=:log,xticks=data.meshes,
            yticks=10.0 .^ collect(floor(log10(mesh_low)):ceil(log10(mesh_high)))),
        panel(4,"Separate finite-N and integration errors","Both metrics normalize by one common continuum voltage peak",
            [series(Float64.(data.meshes),100 .* data.mesh_errors,"Finite N + dt/2","#2563eb"),
             series(Float64.(data.meshes),fill(100data.time_step_error,length(data.meshes)),"dt change at N=$(data.sections)","#d97706"; dashed=true)];
            position=(695,645,450,225),xlabel="LC sections N",ylabel="Peak-normalized error (%)",
            xlim=(first(data.meshes),last(data.meshes)),ylim=(0,1.15maximum(data.mesh_errors)*100))
    ]
    return Plot.document("Transmission-line matching: frequency and convergence",
        "Finite N is an approximation to the PDE, not an exactly equivalent distributed line",
        panels,@sprintf("Worst complex FD mismatch across 0...400 MHz: %.3f%%; relative energy-balance defect: %.3g.",
            100maximum(data.relative_fd_error),data.energy_defect); height=1030)
end

function periodic_plot(data)
    p = data.periodic
    series,panel = Plot.series,Plot.panel
    time = p.time .* 1e9
    difference_limit = max(0.01,1.15maximum((maximum(abs,p.hb_voltage-p.continuum),
        maximum(abs,p.td_voltage-p.continuum),maximum(abs,p.continuum_truncated-p.continuum)))*1e3)
    comparison_limit = max(0.01,1.15maximum(abs,p.hb_voltage-p.td_voltage)*1e3)
    panels = [
        panel(1,"Periodic pulse: HB, TD and exact PDE","The final period of a six-period transient; $(p.harmonics) positive harmonics in HB",
            [series(time,p.continuum,"Telegraph PDE","#15803d"),
             series(time,p.hb_voltage,"LC ladder HB","#d97706"; dashed=true),
             series(time,p.td_voltage,"LC ladder TD","#2563eb"; style=:markers)];
            position=(90,165,450,225),xlabel="Time within period (ns)",ylabel="Load voltage (V)",
            xlim=(0,40),ylim=(-0.15,0.95)),
        panel(2,"HB and FD solve the same linear harmonics","FD waveform uses identical source coefficients and harmonic count",
            [series(time,(p.hb_voltage-p.fd_voltage).*1e3,"HB - FD","#7c3aed"),
             series(time,(p.hb_voltage-p.td_voltage).*1e3,"HB - settled TD","#2563eb")];
            position=(695,165,450,225),xlabel="Time within period (ns)",ylabel="Difference (mV)",
            xlim=(0,40),ylim=(-comparison_limit,comparison_limit)),
        panel(3,"Compare the actual Fourier coefficients","Positive coefficients are half-peak for a single sinusoid; DC is not halved",
            [series(Float64.(0:20),abs.(p.continuum_coefficients[1:21]),"Telegraph PDE","#15803d"),
             series(Float64.(0:20),abs.(node_voltage(p.fd,p.load_node)[1:21]),"LC ladder FD","#2563eb"; style=:crosses),
             series(Float64.(0:20),abs.(p.hb.voltage[1,1:21]),"LC ladder HB","#d97706"; style=:markers)];
            position=(90,645,450,225),xlabel="Harmonic index k (f0 = 25 MHz)",ylabel="|Positive Fourier coefficient| (V)",
            xlim=(0,20),ylim=(0,0.1)),
        panel(4,"Separate finite ladder and harmonic truncation","The exact PDE includes all periodic echoes, not just $(p.harmonics) harmonics",
            [series(time,(p.hb_voltage-p.continuum).*1e3,"HB - exact PDE","#d97706"),
             series(time,(p.td_voltage-p.continuum).*1e3,"TD - exact PDE","#2563eb"; dashed=true),
             series(time,(p.continuum_truncated-p.continuum).*1e3,"PDE truncation","#64748b")];
            position=(695,645,450,225),xlabel="Time within period (ns)",ylabel="Difference (mV)",
            xlim=(0,40),ylim=(-difference_limit,difference_limit))
    ]
    return Plot.document("Periodic validation: FD, HB, transient and telegraph PDE",
        "N=$(data.sections) LC ladder; same periodic source, terminations and Fourier normalization in every periodic comparison",
        panels,@sprintf("HB/FD waveform difference %.3g V; HB/PDE %.4f%%; TD/PDE %.4f%%; PDE harmonic-truncation error %.4f%%.",
            maximum(abs,p.hb_voltage-p.fd_voltage),100p.hb_pde_error,100p.td_pde_error,100p.truncation_error); height=1030)
end

function calculation_notes(data)
    line, pulse = data.line, data.pulse
    return """
    <h2>What is being compared</h2>
    <p>The lossless telegrapher equations are dV/dx = -L' dI/dt and
    dI/dx = -C' dV/dt. They imply the wave equation d²V/dt² = v² d²V/dx².
    Here length=$(line.length) m, L'=$(line.inductance_per_length) H/m and
    C'=$(line.capacitance_per_length) F/m, so Z0=sqrt(L'/C')=$(line_impedance(line)) Ohm
    and the one-way delay is $(line_delay(line)*1e9) ns. Distributed R' and G' are zero.</p>
    <p>The N=$(data.sections) netlist divides the line into symmetric pi cells:
    Lcell=L'*length/N, Ccell=C'*length/N. There are N series inductors and N+1
    grounded capacitors, with half-capacitance at each endpoint. Half-capacitors
    from adjoining cells merge, so total L and C equal the continuum line values.
    The original circuit compiler and trapezoidal transient solver run this actual netlist.</p>
    <h2>Independent exact PDE solution</h2>
    <p>Write V(x,t)=A(t-x/v)+GammaL*A(t-(2*length-x)/v) and
    I(x,t)=[A(t-x/v)-GammaL*A(t-(2*length-x)/v)]/Z0. The boundary conditions
    are V(0,t)+Rs*I(0,t)=Vs(t) and V(length,t)=RL*I(length,t).
    These give GammaS=(Rs-Z0)/(Rs+Z0), GammaL=(RL-Z0)/(RL+Z0), and
    A(t)=[Z0/(Rs+Z0)]*sum_m[(GammaS*GammaL)^m*Vs(t-2*m*tau)].
    Only echoes that can arrive by the observation time are evaluated.
    This is an analytic method-of-characteristics solve of the continuous PDE,
    not a second spatial discretization or a Fourier transform of the ladder response.</p>
    <p>The source is zero outside delay...delay+width, and
    Vs(t)=Vpeak*sin²(pi*(t-delay)/width) inside that interval.
    Vpeak=$(pulse.amplitude) V, delay=$(pulse.delay*1e9) ns and width=$(pulse.width*1e9) ns.
    A smooth pulse resolves the line without deliberately exciting the ladder cutoff.
    Both models start at zero voltage and current. The load pulse is delayed by tau;
    subsequent echoes are separated by 2*tau with voltage ratio GammaS*GammaL.
    The same source and load resistors are included in both models, without hidden port loading.</p>
    <h2>AC and matching metrics</h2>
    <p>The FD ladder solve uses (K+j*2*pi*f*E)X=B with a unit source-voltage phasor.
    The continuum load transfer is
    H(f)=[Z0/(Rs+Z0)]*(1+GammaL)*exp(-j*2*pi*f*tau) /
    [1-GammaS*GammaL*exp(-j*4*pi*f*tau)].
    The phase-error curve is arg(Hladder/Hpde). The pulse error is
    max_time |Vladder-Vpde| divided by one shared peak over position and time.
    It includes both finite-section dispersion and numerical time integration.</p>
    <p>Worst peak-normalized pulse mismatch: $(@sprintf("%.4f",100maximum(data.errors)))%.
    Halving dt changes the response by $(@sprintf("%.4f",100data.time_step_error))%.
    The worst complex FD mismatch is $(@sprintf("%.4f",100maximum(data.relative_fd_error)))%
    across the plotted 0...400 MHz, and $(@sprintf("%.4f",100data.pulse_band_fd_error))%
    over 0...$(@sprintf("%.4g",1e-6/pulse.width)) MHz (the pulse's inverse-width scale, not a strict band limit).
    The relative energy-balance defect is $(@sprintf("%.3g",data.energy_defect)).</p>
    <p>Repeating N=$(data.sections) at dt/2 estimates sensitivity to integration.
    The spatial-refinement panel compares input/load errors at all section counts at that finer step;
    its N^-2 guide is a reference, not an imposed fit. Finite bandwidth and finite N
    cannot exactly reproduce the continuum, particularly for very sharp wavefronts.
    The energy-balance defect is a separate conservation check, not waveform accuracy.</p>
    """
end

function main(; output=joinpath(@__DIR__,"plots"), kwargs...)
    base = comparison_data(; kwargs...)
    periodic = periodic_comparison(base.line,base.pulse,base.trace.circuit; dt=base.dt)
    data = merge(base,(; periodic))
    maximum(data.errors) < 0.01 || error("pulse mismatch exceeded the 1% matching threshold")
    data.time_step_error < 0.1maximum(data.fine_errors) ||
        error("time-step change is too large to isolate the finite-section approximation")
    all(>(0),data.mesh_errors) && all(<(0),diff(data.mesh_errors)) ||
        error("spatial refinement did not improve agreement")
    periodic.hb_fd_error < 1e-10 || error("linear HB and FD harmonic solutions disagree")
    periodic.settling_error < 1e-5 || error("periodic transient has not sufficiently settled")
    max(periodic.hb_pde_error,periodic.td_pde_error) < 0.01 ||
        error("periodic HB/TD pulse mismatch exceeded the 1% PDE matching threshold")
    mkpath(output)
    write(joinpath(output,"telegraph_ladder_responses.svg"),response_plot(data))
    write(joinpath(output,"telegraph_ladder_validation.svg"),validation_plot(data))
    write(joinpath(output,"telegraph_ladder_periodic.svg"),periodic_plot(data))
    write(joinpath(output,"telegraph_ladder_$(data.sections).cir"),ladder_text(data.line; sections=data.sections))
    html = """<!doctype html><html lang="en"><meta charset="utf-8">
    <title>LC ladder versus telegrapher equations</title>
    <style>body{font:16px system-ui;max-width:1250px;margin:30px auto;padding:0 20px;color:#0f172a}
    img{width:100%;height:auto}p{line-height:1.6}code{background:#f1f5f9}</style>
    <h1>$(data.sections)-section LC transmission line versus the exact telegraph PDE</h1>
    <p>Solid green: exact continuum PDE. Dashed colored curves: simulated LC netlist.
    Independent matching at the input, midpoint and load, with repeated reflections.</p>
    <img src="telegraph_ladder_responses.svg" alt="Labeled exact telegraph PDE and $(data.sections)-section LC ladder pulse responses">
    <img src="telegraph_ladder_validation.svg" alt="Continuum and ladder frequency response, dispersion and refinement">
    <h2>Periodic-pulse matching: FD, harmonic balance and transient</h2>
    <img src="telegraph_ladder_periodic.svg" alt="Labeled LC ladder HB, FD harmonics and settled transient versus exact periodic telegraph PDE">
    <p>This separate test repeats the same pulse every 40 ns. The transient starts
    from zero energy and the final period of six is compared with steady HB,
    FD harmonics and the steady-periodic characteristic solution.
    HB and FD both use $(periodic.harmonics) positive harmonics plus DC. An isolated pulse is not
    treated as a periodic steady state. No nonlinear devices are present, so this
    verifies the linear limit of the HB solver, not nonlinear harmonic generation.</p>
    <p>Source coefficients are exact integrals of the periodic raised-cosine pulse.
    Reconstruction uses V(t)=V0+2*real(sum(Vk*exp(j*k*2*pi*f0*t))).
    The PDE Fourier coefficients are the source coefficients multiplied by the
    exact continuum transfer. The green waveform is independently evaluated by
    steady characteristics, with the omitted echo tail bounded below 1e-13 V,
    not reconstructed from the truncated HB harmonics.</p>
    <p>HB/FD waveform difference $(@sprintf("%.3g",maximum(abs,periodic.hb_voltage-periodic.fd_voltage))) V.
    HB/PDE mismatch $(@sprintf("%.4f",100periodic.hb_pde_error))%;
    settled TD/PDE mismatch $(@sprintf("%.4f",100periodic.td_pde_error))%;
    HB/settled TD mismatch $(@sprintf("%.4f",100periodic.hb_td_error))%.
    The continuum's own $(periodic.harmonics)-harmonic truncation error is $(@sprintf("%.4f",100periodic.truncation_error))%.
    The last two transient periods, compared at identical phases, differ by
    $(@sprintf("%.4g",100periodic.settling_error))%, checking settlement separately from PDE matching.</p>
    $(calculation_notes(data))
    <p><a href="telegraph_ladder_$(data.sections).cir">Inspect the actual $(data.sections)-section netlist</a>.
    Its AC source is a unit phasor; the smooth transient pulse is supplied explicitly
    by the example, rather than mislabeling an AC card as a transient waveform.</p>
    </html>"""
    write(joinpath(output,"telegraph_ladder_comparison.html"),html)
    @printf("N=%d; Z0=%.3f Ohm; delay=%.3f ns; dt=%.3f ps\n",
        data.sections,line_impedance(data.line),line_delay(data.line)*1e9,data.dt*1e12)
    @printf("Input/midpoint/load peak-normalized pulse errors: %.6f%% / %.6f%% / %.6f%%\n",
        (100 .* data.errors)...)
    @printf("dt vs dt/2 change %.6f%%; worst FD complex mismatch %.6f%%\n",
        100data.time_step_error,100maximum(data.relative_fd_error))
    @printf("Worst complex FD mismatch up to inverse pulse width: %.6f%%; energy defect %.3g\n",
        100data.pulse_band_fd_error,data.energy_defect)
    println("Finer-step spatial errors: ", data.meshes, " -> ", 100 .* data.mesh_errors, " %")
    @printf("Periodic HB/PDE %.6f%%; TD/PDE %.6f%%; HB/FD %.3g V; PDE truncation %.6f%%\n",
        100periodic.hb_pde_error,100periodic.td_pde_error,
        maximum(abs,periodic.hb_voltage-periodic.fd_voltage),100periodic.truncation_error)
    @printf("Last-period settling change: %.6g%%\n",100periodic.settling_error)
    println("Dashboard: ",joinpath(output,"telegraph_ladder_comparison.html"))
    return data
end

if abspath(PROGRAM_FILE) == @__FILE__
    previous_threads = BLAS.get_num_threads()
    try
        BLAS.set_num_threads(1)
        main()
    finally
        BLAS.set_num_threads(previous_threads)
    end
end

end
