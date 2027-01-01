using PadeTaylor
using Test

# `Pkg.test(; test_args = ["atlas", "curves"])` runs the groups it names, each a directory here; no argument runs all.
wants(group) = isempty(ARGS) || group in ARGS

@testset "Package entry point" begin
    @test Base.PkgId(PadeTaylor).uuid == Base.UUID("d2ce6000-36c1-4e71-a72f-f9f54751384f")
    @test realpath(pathof(PadeTaylor)) == realpath(joinpath(@__DIR__, "..", "src", "PadeTaylor.jl"))
end

# Fixtures: number types, sequences, equations and an oracle for ℘.
include("series/types.jl")
include("series/numbers.jl")
include("jets/equations.jl")
include("jets/weierstrass.jl")

# Nearly all the time is compilation, which threads can share. A test set records
# from several tasks since Julia 1.13. Earlier versions run one file at a time.
function side_by_side(files...)
    VERSION < v"1.13" && return foreach(run -> run(), files)
    return @sync foreach(run -> Threads.@spawn(run()), files)
end
if wants("core")
    side_by_side(
        () -> include(joinpath(@__DIR__, "series/exact.jl")),
        () -> include(joinpath(@__DIR__, "series/numeric.jl")),
        () -> include(joinpath(@__DIR__, "jets/exact.jl")),
        () -> include(joinpath(@__DIR__, "jets/solutions.jl")),
        () -> include(joinpath(@__DIR__, "jets/numeric.jl")),
        () -> include(joinpath(@__DIR__, "jets/covariance.jl")),
        () -> include(joinpath(@__DIR__, "jets/failures.jl")),
        () -> include(joinpath(@__DIR__, "jets/compiled.jl")),
    )
    # These measure allocations and count operations, so nothing else may run.
    include("series/interface.jl")
    include("jets/workspace.jl")
end

wants("approximants") && include("approximants/runtests.jl")
wants("validated") && include("validated/runtests.jl")
wants("geometry") && include("geometry/runtests.jl")

wants("atlas") && include("atlas/interface.jl")
wants("atlas") && include("atlas/growth.jl")
wants("atlas") && include("atlas/first_use.jl")
wants("atlas") && include("atlas/poles.jl")
wants("atlas") && include("atlas/taylor_data.jl")
wants("atlas") && include("atlas/weierstrass.jl")
wants("surfaces") && include("surfaces/paths.jl")
wants("surfaces") && include("surfaces/transport.jl")

wants("curves") && include("curves/implicit.jl")
wants("curves") && include("curves/theta.jl")

wants("makers") && include("makers/runtests.jl")
