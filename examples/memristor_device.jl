# A user-defined memristor with an internal state, written with `@device`.
#
#   julia --project=. examples/memristor_device.jl
#
# Linear ion-drift memristor (Strukov et al. 2008) with a Joglekar window:
#   M(w) = Ron w + Roff (1 - w),   i = v / M(w),   dw/dt = k i (1 - (2w - 1)^2).
# The state `w` is an internal unknown of the device (`state(:w, :voltage)`;
# its equation is `d Q(w)/dt + I(w) = 0`). The circuit is a sine source with a
# series resistor; adaptive nonlinear TD is compared with an independent RK4
# integration of the scalar state equation, and the pinched hysteresis loop
# (current zero whenever the voltage is zero) is checked.
using CircuitDynamics

@device Memristor(p, n; ron=100.0, roff=16e3, k=5e6) energy=:passive begin
    w = state(:w, :voltage)
    m = ron * w + roff * (1 - w)
    i = V(p, n) / m
    I(p, n) <= i                         # memristive current p → n
    Q(w) <= w                            # dw/dt …
    I(w) <= -k * i * (1 - (2w - 1)^2)    # … = k i F(w)
end

"Independent reference: RK4 on dw/dt with i = vs(t) / (R + M(w))."
function memristor_reference(times, amplitude, frequency, rseries, w0; ron=100.0, roff=16e3, k=5e6, substeps=200)
    rate(t, w) = k * amplitude * sin(2π * frequency * t) / (rseries + ron * w + roff * (1 - w)) * (1 - (2w - 1)^2)
    w = zeros(length(times))
    w[1] = w0
    for j in 2:length(times)
        h = (times[j] - times[j - 1]) / substeps
        x, t = w[j - 1], times[j - 1]
        for _ in 1:substeps
            k1 = rate(t, x); k2 = rate(t + h / 2, x + h * k1 / 2)
            k3 = rate(t + h / 2, x + h * k2 / 2); k4 = rate(t + h, x + h * k3)
            x += h * (k1 + 2k2 + 2k3 + k4) / 6
            t += h
        end
        w[j] = x
    end
    return w
end

function memristor_device(; frequency=1e3, amplitude=1.0, rseries=10.0, w0=0.5, periods=2, points=401,
                          ron=100.0, roff=16e3, k=5e6)
    device = Memristor(; ron, roff, k)
    instance = device_instance(device, "xm"; terminals=["a", "0"])
    registry = load_model_catalog()
    circuit = compile_nonlinear(ModelAssembly(registry, parse_netlist("V1 s 0 DC 0\nR1 s a $rseries");
        instances=[instance]))
    times = range(0, periods / frequency; length=points)
    # The state is a storage coordinate: give its initial value (at DC any w is an equilibrium).
    result = solve_transient(circuit, times; waveforms=Dict("v1" => t -> amplitude * sin(2π * frequency * t)),
        initial=Dict("xm.w" => w0), reltol=1e-6)
    w = result.state[findfirst(==("xm.w"), circuit.unknown_names), :]
    v = node_voltage(result, "a")
    i = result.currents["xm.p"]
    reference = memristor_reference(collect(times), amplitude, frequency, rseries, w0; ron, roff, k)
    # Pinched loop: at the source zero crossings (t = k/(2f)) the device current vanishes.
    zero_crossings = [argmin(abs.(times .- k / (2frequency))) for k in 1:(2periods - 1)]
    return (; circuit, result, time=collect(times), w, v, i, reference,
        state_error=maximum(abs, w - reference), pinch=maximum(abs, i[zero_crossings]) / maximum(abs, i),
        resistance=extrema(ron .* w .+ roff .* (1 .- w)))
end

if abspath(PROGRAM_FILE) == @__FILE__
    r = memristor_device()
    println("state w ∈ [$(round(minimum(r.w); digits=4)), $(round(maximum(r.w); digits=4))]; ",
        "max |w - RK4 reference| = $(round(r.state_error; sigdigits=2))")
    println("memristance range $(round(r.resistance[1]; digits=1)) … $(round(r.resistance[2]; digits=1)) Ω; ",
        "|i(v=0)|/max|i| = $(round(r.pinch; sigdigits=2)) (pinched hysteresis)")
    println("$(r.result.accepted_steps) accepted / $(r.result.rejected_steps) rejected adaptive steps")
end
