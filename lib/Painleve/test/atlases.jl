# The atlases of examples/painleve_rational_atlas.jl. The pole fields of the other cases take a few
# seconds more each.
module RationalAtlases
include("../../../examples/painleve_rational_atlas.jl")
end
using .RationalAtlases: CASES
@testset "Pole field of a rational solution: $(case[1])" for case in CASES[[3, 5, 6]]
    name, equation, solution, box, coordinate = case
    @test setprecision(() -> RationalAtlases.verify(name, equation, solution(), box, coordinate), BigFloat, 256)
end

module ClassicalAtlases
include("../../../examples/painleve_classical_atlas.jl")
end
@testset "Pole field of a classical solution: $(case[1])" for case in ClassicalAtlases.CLASSICAL[[1, 2, 5]]
    name, solution, box = case
    @test ClassicalAtlases.verify(name, solution(1), box; reads=100)
end
