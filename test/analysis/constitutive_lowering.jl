using Test
using CircuitDynamics

@testset "Equation-level JC constitutive lowering" begin
    cd = CircuitDynamics
    vq = ConstitutiveQuantity("v", :voltage, :volt)
    iq = ConstitutiveQuantity("i", :current, :ampere)
    pq = ConstitutiveQuantity("phase", :phase, :radian)
    fq = ConstitutiveQuantity("flux", :flux, :weber)
    cq = ConstitutiveQuantity("charge", :charge, :coulomb)

    function flux_model(law; multiplier=1.0, offset=0.0, static=y -> -y[1])
        kernel = y -> (cd.SVector(multiplier*law(y[2])+offset),
            cd.SVector(multiplier*static(y)), nothing, nothing)
        return BranchConstitutive([vq,iq], [vq], [fq], [2], kernel)
    end
    function phase_model(law; phi=2.0, conductance=0.0, capacitance=0.0,
                         multipliers=(1.0,1.0))
        a,b = multipliers
        kernel = y -> (cd.SVector(a*(capacitance*y[1]+7), b*(phi*y[3]+9)),
            cd.SVector(a*(conductance*y[1]+law(y[3])-y[2]), -b*y[1]),
            nothing, nothing)
        return BranchConstitutive([vq,iq,pq], [iq,vq], [cq,fq], [1,3], kernel)
    end
    function admittance_model(charge, current; multiplier=1.0)
        kernel = y -> (cd.SVector(multiplier*charge(y[1])+3),
            cd.SVector(multiplier*(current(y[1])-y[2])), nothing, nothing)
        return BranchConstitutive([vq,iq], [iq], [cq], [1], kernel)
    end

    @testset "Anonymous implicit flux laws and generic series reversion" begin
        calls = Ref(0)
        law = x -> begin
            calls[] += 1
            2x+x^3/3
        end
        descriptor = cd._hb_lower_constitutive(flux_model(law))
        @test calls[] == 1
        @test descriptor.kind == :inductive
        @test descriptor.inverse
        @test descriptor.phase_index === nothing
        @test descriptor.phi_bar === nothing
        @test descriptor.inductance == 2
        @test cd._hb_constitutive_flux(descriptor, 3) == 15
        @test_throws ArgumentError cd._hb_polynomial_cpr(descriptor, 2)
        @test_throws ArgumentError cd._hb_polynomial_cpr(descriptor, 2; allow_approximation=false)
        cpr = cd._hb_polynomial_cpr(descriptor, 2; allow_approximation=true)
        @test cpr.approximate
        @test !cpr.sinusoidal
        @test cpr.coefficients ≈ [1,0,-1/6,0,1/12]

        # Geometric and kinetic terms come solely from the anonymous equation.
        lg, lk, star, phi = 3.0, 2.0, 4.0, 5.0
        descriptor = cd._hb_lower_constitutive(flux_model(i ->
            (lg+lk)*i + lk*i*(i/star)^2/3))
        a = lk/(lg+lk)*(phi/((lg+lk)*star))^2
        cpr = cd._hb_polynomial_cpr(descriptor, phi; allow_approximation=true)
        @test cpr.coefficients ≈ [1,0,-a/3,0,a^2/3]

        # Reversion includes even powers and arbitrary higher-order terms.
        descriptor = cd._hb_lower_constitutive(flux_model(i ->
            i+0.2i^2+0.3i^3+0.07i^4+0.02i^5+0.003i^7))
        cpr = cd._hb_polynomial_cpr(descriptor, 1; degree=9, allow_approximation=true)
        expected = [1,-0.2,-0.22,0.19,0.1044,-0.21924,-0.025352,0.2654208,-0.0807004]
        @test cpr.coefficients ≈ expected
        # Composition proves the computed formal series is the inverse to order 9.
        flux_series = cd._hb_lowering_series(descriptor.relation, 9)
        composed = cd._hb_lowering_series_compose(flux_series, [0;cpr.coefficients], 9)
        @test composed ≈ [0,1,zeros(8)...] atol=1e-14

        linear = cd._hb_lower_constitutive(flux_model(i -> 3i; multiplier=-2, offset=11))
        @test linear.inductance == 3
        exact = cd._hb_polynomial_cpr(linear, 7; degree=1)
        @test exact == (; coefficients=[1.0], sinusoidal=false, approximate=false)
        analytic = cd._hb_lower_constitutive(flux_model(exp))
        @test analytic.inductance == 1
        @test cd._hb_constitutive_flux(analytic, 0) == 0
        @test cd._hb_constitutive_flux(analytic, 1) ≈ exp(1)-1
        @test cd._hb_polynomial_cpr(analytic, 1; allow_approximation=true).coefficients ≈
            [1,-1/2,1/3,-1/4,1/5]
        @test_throws ArgumentError cd._hb_lower_constitutive(flux_model(i -> -i))
        @test_throws ArgumentError cd._hb_lower_constitutive(flux_model(i -> i^3))
        @test cd._hb_lower_constitutive(flux_model(i -> i+1)).inductance == 1
        @test_throws ArgumentError cd._hb_lower_constitutive(flux_model(identity; static=y -> y[2]-y[1]))
        @test_throws ArgumentError cd._hb_lower_constitutive(flux_model(identity; static=y -> -y[1]+1))
    end

    @testset "Exact polynomial and sine current-phase equations" begin
        descriptor = cd._hb_lower_constitutive(phase_model(x -> 4x+2x^2+3x^7;
            conductance=0.25, capacitance=0.5, multipliers=(-3.0,2.0)))
        @test descriptor.kind == :inductive
        @test !descriptor.inverse
        @test descriptor.inductance == 0.5
        @test descriptor.phi_bar == 2
        @test descriptor.phase_index == 3
        @test descriptor.conductance == 0.25
        @test descriptor.capacitance == 0.5
        cpr = cd._hb_polynomial_cpr(descriptor, 2; degree=3)
        @test !cpr.approximate
        @test !cpr.sinusoidal
        @test cpr.coefficients == [1,0.5,0,0,0,0,0.75]
        scaled = cd._hb_polynomial_cpr(descriptor, 4; degree=1)
        @test scaled.coefficients == [1,1,0,0,0,0,48]
        @test_throws ArgumentError cd._hb_constitutive_flux(descriptor, 1)

        sine = cd._hb_lower_constitutive(phase_model(x -> 3sin(x)))
        @test cd._hb_polynomial_cpr(sine, 2) ==
            (; coefficients=[1.0], sinusoidal=true, approximate=false)
        @test_throws ArgumentError cd._hb_polynomial_cpr(sine, 1)
        sine_scaled = cd._hb_polynomial_cpr(sine, 1; allow_approximation=true)
        @test sine_scaled.approximate && !sine_scaled.sinusoidal
        @test sine_scaled.coefficients ≈ [1,0,-1/24,0,1/1920]

        exponential = cd._hb_lower_constitutive(phase_model(x -> 2*(exp(x)-1)))
        @test_throws ArgumentError cd._hb_polynomial_cpr(exponential, 2)
        cpr = cd._hb_polynomial_cpr(exponential, 2; degree=4, allow_approximation=true)
        @test cpr.coefficients ≈ [1,1/2,1/6,1/24]
        @test cpr.approximate
        cosine = cd._hb_lower_constitutive(phase_model(x -> x+1-cos(x)))
        cpr = cd._hb_polynomial_cpr(cosine, 2; degree=4, allow_approximation=true)
        @test cpr.coefficients ≈ [1,1/2,0,-1/24]
        rational = cd._hb_lower_constitutive(phase_model(x -> x/(1+x^2)))
        cpr = cd._hb_polynomial_cpr(rational, 2; allow_approximation=true)
        @test cpr.coefficients ≈ [1,0,-1,0,1]

        @test_throws ArgumentError cd._hb_lower_constitutive(phase_model(x -> x+1))
        @test_throws ArgumentError cd._hb_lower_constitutive(phase_model(x -> -sin(x)))
        @test_throws ArgumentError cd._hb_lower_constitutive(phase_model(identity; phi=-1))
        @test_throws ArgumentError cd._hb_lower_constitutive(phase_model(identity; conductance=-1))
        @test_throws ArgumentError cd._hb_lower_constitutive(phase_model(identity; capacitance=-1))
        @test_throws ArgumentError cd._hb_polynomial_cpr(sine, 0)
        @test_throws ArgumentError cd._hb_polynomial_cpr(sine, Inf)
        @test_throws ArgumentError cd._hb_polynomial_cpr(sine, 2; degree=0)
        @test_throws ArgumentError cd._hb_polynomial_cpr(sine, 2; degree=65)
    end

    @testset "Linear admittance only; no discarded physics" begin
        descriptor = cd._hb_lower_constitutive(admittance_model(v -> 2v, v -> 3v;
            multiplier=-2))
        @test descriptor.kind == :admittance
        @test descriptor.inductance == Inf
        @test descriptor.conductance == 3
        @test descriptor.capacitance == 2
        @test_throws ArgumentError cd._hb_polynomial_cpr(descriptor, 1)
        @test_throws ArgumentError cd._hb_lower_constitutive(admittance_model(v -> v+v^3, identity))
        @test_throws ArgumentError cd._hb_lower_constitutive(admittance_model(identity, v -> v+v^3))
        @test_throws ArgumentError cd._hb_lower_constitutive(admittance_model(v -> -v, identity))
        @test_throws ArgumentError cd._hb_lower_constitutive(admittance_model(identity, v -> -v))

        extra_storage = BranchConstitutive([vq,iq,pq], [iq,vq], [cq,fq], [1,2,3],
            y -> (cd.SVector(y[1]+y[2], 2y[3]), cd.SVector(y[3]-y[2], -y[1]),
                nothing, nothing))
        extra_voltage = BranchConstitutive([vq,iq,pq], [iq,vq], [cq,fq], [1,3],
            y -> (cd.SVector(y[1], 2y[3]), cd.SVector(y[3]+y[1]^2-y[2], -y[1]),
                nothing, nothing))
        @test_throws ArgumentError cd._hb_lower_constitutive(extra_storage)
        @test_throws ArgumentError cd._hb_lower_constitutive(extra_voltage)
    end

    @testset "Tracing failures are actionable and do not swallow kernel bugs" begin
        for bad in (i -> i > 0 ? i : 2i, i -> Float64(i), i -> Int(i),
                    i -> iszero(i) ? i : 2i, i -> abs(i), i -> sqrt(i),
                    i -> i^0.5, i -> i^1000)
            err = try
                cd._hb_lower_constitutive(flux_model(bad))
            catch e
                e
            end
            @test err isa ArgumentError
            @test occursin("cannot be lowered to JC", sprint(showerror, err))
        end
        typed = BranchConstitutive([vq,iq], [vq], [fq], [2],
            (y::AbstractVector{Float64}) -> ([y[2]],[-y[1]],[0.0 1.0],[-1.0 0.0]))
        @test_throws ArgumentError cd._hb_lower_constitutive(typed)
        sentinel = ErrorException("original kernel failure")
        try
            cd._hb_lower_constitutive(flux_model(i -> throw(sentinel)))
            @test false
        catch e
            @test e === sentinel
        end
    end

    @testset "Two-terminal existing-equation lowering" begin
        device = TerminalDevice("anonymous flux", ("a","b"),
            (y,p) -> begin
                v, i = y[1]-y[2], y[3]
                cd.SVector(0.5v, -0.5v, 11+2i+i^3/3),
                    cd.SVector(i+0.25v, -i-0.25v, -v)
            end; states=(("current",:current),))
        descriptor = cd._hb_lower_constitutive(device)
        @test descriptor.inductance == 2
        @test descriptor.conductance == 0.25
        @test descriptor.capacitance == 0.5
        @test descriptor.phase_index === nothing
        @test descriptor.phi_bar === nothing
        @test cd._hb_constitutive_flux(descriptor, 3) == 15
        cpr = cd._hb_polynomial_cpr(descriptor, 2; allow_approximation=true)
        @test cpr.coefficients ≈ [1,0,-1/6,0,1/12]
        resistor_capacitor = TerminalDevice("anonymous RC", ("a","b"),
            (y,p) -> begin
                v = y[1]-y[2]
                cd.SVector(2v+3, -2v+8), cd.SVector(3v, -3v)
            end)
        descriptor = cd._hb_lower_constitutive(resistor_capacitor)
        @test descriptor.kind == :admittance
        @test descriptor.conductance == 3
        @test descriptor.capacitance == 2
        common_mode = TerminalDevice("common-mode-dependent", ("a","b"),
            (y,p) -> (cd.SVector(zero(y[1]),zero(y[2])),
                cd.SVector(y[1]+y[2],-y[1]-y[2])))
        @test_throws ArgumentError cd._hb_lower_constitutive(common_mode)
        nonlinear_capacitor = TerminalDevice("nonlinear C", ("a","b"),
            (y,p) -> begin
                v = y[1]-y[2]
                cd.SVector(v+v^3,-v-v^3), cd.SVector(zero(v),zero(v))
            end)
        @test_throws ArgumentError cd._hb_lower_constitutive(nonlinear_capacitor)
        scaled_state = TerminalDevice("scaled internal current", ("a","b"),
            (y,p) -> (cd.SVector(zero(y[1]),zero(y[2]),2y[3]),
                cd.SVector(2y[3],-2y[3],y[2]-y[1]));
            states=(("current",:current),))
        @test_throws ArgumentError cd._hb_lower_constitutive(scaled_state)
    end
end
