using PadeTaylor
using Test

# oracle: exact
@testset "Package entry point" begin
    @test Base.PkgId(PadeTaylor).uuid == Base.UUID("d2ce6000-36c1-4e71-a72f-f9f54751384f")
    @test realpath(pathof(PadeTaylor)) == realpath(joinpath(@__DIR__, "..", "src", "PadeTaylor.jl"))
end

# Fixtures: number types, sequences, equations and an oracle for ℘.
include("series/types.jl")
include("series/numbers.jl")
include("jets/equations.jl")
include("jets/weierstrass.jl")

include("series/exact.jl")
include("series/numeric.jl")
include("series/interface.jl")
include("jets/exact.jl")
include("jets/solutions.jl")
include("jets/numeric.jl")
include("jets/covariance.jl")
include("jets/workspace.jl")
include("jets/failures.jl")
