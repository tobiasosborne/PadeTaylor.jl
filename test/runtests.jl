using PadeTaylor
using Test

# oracle: exact
@testset "Package entry point" begin
    @test Base.PkgId(PadeTaylor).uuid == Base.UUID("d2ce6000-36c1-4e71-a72f-f9f54751384f")
    @test realpath(pathof(PadeTaylor)) == realpath(joinpath(@__DIR__, "..", "src", "PadeTaylor.jl"))
end

include("approximants/runtests.jl")
