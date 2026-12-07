module ComparisonPlotsTests

using Test
using CircuitDynamics

include(joinpath(@__DIR__, "..", "..", "examples", "netlist_resonator_plots.jl"))
const Plots = NetlistResonatorPlots

@testset "Offline SVG renderer validates data, scales and labels" begin
    curve = Plots.series([0, 1, 2], [0, 1, -1], "TD & AC", "#2563eb")
    svg = Plots.panel(1, "<comparison>", "voltage & current", [curve];
        position=(90, 165, 450, 225), xlabel="Time (ns)", ylabel="Voltage (V)",
        xlim=(0, 2), ylim=(-1, 1))
    @test occursin("&lt;comparison&gt;", svg)
    @test occursin("voltage &amp; current", svg)
    @test occursin("TD &amp; AC", svg)
    @test occursin("clip-path=\"url(#panel-1)\"", svg)
    @test occursin("<polyline", svg)
    @test_throws DimensionMismatch Plots.series([0], [0, 1], "bad", "#000000")
    @test_throws DimensionMismatch Plots.series([], [], "empty", "#000000")
    @test_throws ArgumentError Plots.series([0], [NaN], "bad", "#000000")
    @test_throws ArgumentError Plots.series([Inf], [0], "bad", "#000000")
    @test_throws ArgumentError Plots.series([0], [0], "bad", "#000000"; style=:unknown)
    for options in ((; xlim=(0, 0)), (; ylim=(Inf, 2)), (; xscale=:unknown),
                    (; xscale=:log), (; yscale=:log, ylim=(1, 2)))
        base = (; position=(90, 165, 450, 225), xlabel="Time", ylabel="Voltage",
                xlim=(0, 2), ylim=(-1, 1))
        @test_throws ArgumentError Plots.panel(1, "bad", "", [curve]; merge(base, options)...)
    end
end

@testset "RLC comparison plots reuse validated TD/AC/HB data" begin
    mktempdir() do directory
        result = Plots.main(directory)
        @test all(isfile, (result.waveform_path, result.frequency_path, result.html_path))
        @test length(result.data.comparisons) == 3
        @test length(result.sweep.sampled) == 9
        @test length(result.sweep.ac) == 2001
        @test maximum(abs, 2 .* result.sweep.hb - result.sweep.sampled_ac) < 1e-11
        @test result.sweep.errors ≈ abs.(result.sweep.td - result.sweep.hb) ./ abs.(result.sweep.hb)
        @test maximum(result.sweep.errors) < 1.5e-4
        @test all(result.data.errors[1:end-1] ./ result.data.errors[2:end] .> 3.9)
        waveform = read(result.waveform_path, String)
        frequency = read(result.frequency_path, String)
        html = read(result.html_path, String)
        @test length(collect(eachmatch(r"<g role=\"group\"", waveform))) == 4
        @test length(collect(eachmatch(r"<g role=\"group\"", frequency))) == 3
        @test occursin("Voltage difference (mV)", waveform)
        @test occursin("Time step (ps)", waveform)
        @test occursin("Capacitor voltage (V peak)", frequency)
        @test occursin("Capacitor phase (degrees)", frequency)
        @test startswith(html, "<!doctype html>")
        @test occursin(waveform, html) && occursin(frequency, html)
        @test !occursin(r"<script|(src|href)=\"https?://", html)
        @test !occursin("NaN", html)
    end
    circuit = compile_netlist(joinpath(@__DIR__, "..", "..", "examples", "netlists", "rlc_driven.cir"))
    comparison = Plots.NetlistResonatorExample.transient_comparison
    @test_throws ArgumentError comparison(circuit, 0)
    @test_throws ArgumentError comparison(circuit, 1e6; samples=0)
    @test_throws ArgumentError comparison(circuit, 1e6; window_periods=101)
end

end
