@testset "Touchstone formats and ordering" begin
    for p in (1, 2, 3, 4), fmt in (:RI, :MA, :DB)
        f = Frequency([1, 2, 3]; unit=:GHz)
        s = reshape(ComplexF64.(1:p*p*3) ./ 100 .+ 0.01im, p, p, 3)
        n = Network(f, s; name="fixture")
        io = IOBuffer()
        write_touchstone(io, n; unit=:MHz, format=fmt)
        seekstart(io)
        result = read_touchstone(io; nports=p)
        @test result.frequency == f
        @test result.s ≈ n.s atol=1e-13
        @test result.z0 == n.z0
    end
    io = IOBuffer("# GHz S RI R 50\n1 1 0 2 0\n 3 0 4 0 ! continued record\n")
    @test read_touchstone(io; nports=2).s[:, :, 1] == [1 3; 2 4]
    io = IOBuffer("# Hz S RI R 50\n1 1 0 2 0 3 0 4 0 5 0 6 0 7 0 8 0 9 0\n")
    @test read_touchstone(io; nports=3).s[:, :, 1] == [1 2 3; 4 5 6; 7 8 9]
    @test read_touchstone(IOBuffer("1 0.5 90\n"); nports=1).s[1, 1, 1] ≈ 0.5im
    @test read_touchstone(IOBuffer("# Hz S RI R 50\n1D9 0 0\n"); nports=1).frequency.hz == [1e9]
    mktempdir() do dir
        path = joinpath(dir, "roundtrip.s2p")
        n = attenuator(Frequency([1, 2]), 3)
        @test write_touchstone(path, n) == path
        @test read_touchstone(path).s ≈ n.s
        @test_throws ArgumentError write_touchstone(joinpath(dir, "bad.s1p"), n)
        @test_throws ArgumentError write_touchstone(path, renormalize(n, [50, 75]))
        @test read_touchstone(path).s ≈ n.s
    end
end

@testset "Unsupported or malformed Touchstone fails explicitly" begin
    for text in ("[Version] 2.0\n", "# GHz Y RI R 50\n", "# GHz S XX R 50\n",
                 "# GHz S RI R 0\n", "# GHz S RI R 50\n1 x 0\n",
                 "# GHz S RI R 50\n1 Inf 0\n", "# GHz S RI R 50\n1 0\n",
                 "# GHz S RI R 50\n1 0 0\n# GHz S RI R 50\n",
                 "! Port Impedance 50 0\n1 0 0\n")
        @test_throws ArgumentError read_touchstone(IOBuffer(text); nports=1)
    end
    @test_throws ArgumentError write_touchstone(IOBuffer(), matched(Frequency([1])); format=:DB)
    noise_text = "# GHz S RI R 50\n1 0 0 1 0 1 0 0 0\n0.1 1 0 0 1\n0.2 1 0 0 1\n"
    @test_throws ArgumentError read_touchstone(IOBuffer(noise_text); nports=2)
end
