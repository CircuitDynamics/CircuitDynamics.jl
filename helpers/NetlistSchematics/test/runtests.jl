using Test
using NetlistSchematics

@testset "NetlistSchematics" begin
    include("parser.jl")
    include("symbols.jl")
    include("layout.jl")
    include("svg.jl")
    include("stress.jl")
    include("blocks.jl")
    include("hierarchical.jl")
    include("metacomponents.jl")
    include("styles.jl")
end
