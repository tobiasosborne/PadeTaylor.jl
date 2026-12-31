# The jet solves the equation, and Newton's iteration finds the same one.
module JetSolutions

# Glue code runs once, so it is interpreted and not compiled.
Base.Experimental.@compiler_options compile = min optimize = 0 infer = false

using PadeTaylor, Test
using ..Equations

coefficients(u::Series) = (collect(u),)
coefficients(u) = Tuple(map(collect, u))
exact_jet(p, c::Case, scale, n) = jet(p, c.centre, c.state, scale, n)

"Substitute the jet in the equation with series arithmetic only."
solves(c::Case, u, scale) = solves(c, c.shape, u, scale)
function solves(c::Case, ::Val{D}, u, scale) where {D}
    z = Series([k == 0 ? c.centre : k == 1 ? big(scale) : zero(c.centre) for k in 0:order(u)])
    derivatives = accumulate((s, _) -> derivative(s) / scale, 1:D; init = u)
    m = order(u) - D
    cut(s) = Series(s[0:m])
    return c.f(cut(z), cut(u), map(cut, derivatives[1:(D - 1)])...) == derivatives[D]
end
function solves(c::Case, ::Val{0}, u, scale)
    z = Series([k == 0 ? c.centre : k == 1 ? big(scale) : zero(c.centre) for k in 0:order(u[1])])
    cut(s) = Series(s[0:(order(s) - 1)])
    return all(map(==, c.f(cut(z), map(cut, u)), map(s -> derivative(s) / scale, u)))
end

function check_solution(c)
    u = exact_jet(problem(c), c, 1 // 3, 14)
    first_entries = c.shape == Val(0) ? map(s -> s[0], Tuple(u)) : ntuple(j -> u[j - 1] * factorial(j - 1) * 3^(j - 1), length(c.state))
    same = coefficients(exact_jet(opaque(c), c, 1 // 3, 14)) == coefficients(u)
    return (solves = solves(c, u, 1 // 3), starts = first_entries == Tuple(c.state), same = same)
end

# The jet is the only series with this germ that solves the equation, and both
# algorithms return it.
# oracle: law `Tape.jet_solves`, `Tape.solves_unique`
@testset "The equation holds: $(c.name)" for (c, result) in zip(exact_cases, side_by_side(check_solution, exact_cases))
    @test result.solves
    @test result.starts
    @test result.same
end

# oracle: exact number of correct coefficients, m → 2m + 1
@testset "Newton's iteration doubles" begin
    for c in exact_cases
        p, D = opaque(c), length(c.state) # components of the first-order system
        N = c.shape == Val(0) ? D : 1
        truth = coefficients(exact_jet(problem(c), c, 1 // 1, 34))
        state(k, i) = N > 1 ? truth[i][k + 1] : truth[1][k + i] * prod(k + l for l in 1:(i - 1); init = 1)
        y = PadeTaylor.initial_iterate(Rational{BigInt}, c.state, big(1) // 1, D, N == 1 && D > 1)
        m = 1
        for step in 1:4
            y = PadeTaylor.newton_step(p, c.centre, big(1) // 1, y, 2m + 1) # room for one more than promised
            agrees(k) = all(i -> PadeTaylor.plain(y[i])[k] == state(k, i), 1:D)
            m = 2m + 1
            @test all(agrees, 0:(m - 1)) && order(y[1].s) == m
            @test m == 2^(step + 1) - 1
        end
    end
end

end
