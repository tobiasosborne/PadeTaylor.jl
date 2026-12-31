# Domains, depth, coordinates, the spatial index and the exact cover test.

using PadeTaylor, Random, Test
using PadeTaylor: Root

include("oracles.jl")
include("families.jl")

# oracle: exact
@testset "Geometry" begin
    include("numbers.jl")
    include("degeneracies.jl")
    include("cover.jl")
    include("covariance.jl")
    include("index.jl")
    include("domains.jl")
    include("coordinates.jl")
end
