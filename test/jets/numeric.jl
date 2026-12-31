# Jets in floating point.
module JetAccuracy

# Glue code runs once, so it is interpreted and not compiled.
Base.Experimental.@compiler_options compile = min optimize = 0 infer = false

using PadeTaylor, Test, SpecialFunctions
using ..Equations, ..Weierstrass

const weierstrass = ODE((z, u, p) -> 6u^2; order = 2)
ulps(u, reference) = Float64(abs(u - reference) / abs(reference) / eps(real(typeof(u))))

"The jet about `z` in the type of `z` and at 256 bits, the oracle at 400 bits, and its own defect."
function weierstrass_jets(z)
    setprecision(BigFloat, 400)
    state, ζ, c = germ(typeof(z), z)
    reference = taylor(ζ, c, 40) .* big(0.5) .^ (0:40)
    defect = abs(taylor(ζ, c, 1)[2] - state[2])
    setprecision(BigFloat, 256)
    u = jet(weierstrass, 0.0, state, 0.5, 40)
    return u, jet(weierstrass, big(0.0), map(big, state), big(0.5), 40), reference, defect
end

# The germ has no input error (see `Weierstrass.germ`), and near a pole no
# coefficient is small by cancellation, so relative errors of single coefficients
# are meaningful. `PLAN.md` asks for 50 units in the last place; 8 is what an
# error growing like a few roundings per order allows.
# oracle: independent Laurent series of ℘ re-expanded at 400 bits
@testset "℘ at $z" for z in (0.4, 0.7 + 0.2im, 0.3 - 0.6im, -0.9, 1.0 + 0.5im)
    u, v, reference, defect = weierstrass_jets(z)
    @test defect < 1.0e-100 # the oracle satisfies ℘′² = 4℘³ - g₃
    @test maximum(k -> ulps(u[k], reference[k + 1]), 0:40) <= 8
    @test maximum(k -> abs(v[k] / reference[k + 1] - 1), 0:40) <= 8 * big(2.0)^-255
end

# The library is the weaker side: against 256-bit values its error reaches 33 eps
# in this region, in the germ and in the comparison. Hence 128 eps. The exact
# test about 0 is in `exact.jl`.
# oracle: independent SpecialFunctions evaluates Ai and Bi by asymptotics and quadrature
@testset "Airy functions about $z" for z in (0.0, -3.0, 2.0, 1.0 - 2.0im)
    airy = ODE((z, u, p) -> z * u; order = 2)
    for (f, g) in ((airyai, airyaiprime), (airybi, airybiprime))
        u = jet(airy, z, (f(z), g(z)), 1.0, 40)
        size = sum(abs, u)
        @test all(abs(u(t) - f(z + t)) <= 128eps() * size for t in (-1.0, 0.3, 1.0im, 0.6 - 0.8im))
    end
end

# u³ = 1e-450 is below the range of Float64, but its logarithm is not. The unit of
# the node enters the leading value.
# oracle: independent the same germ at 256 bits, where nothing is out of range
@testset "Logarithm of a value out of range: $T" for T in (Float64, ComplexF64)
    eq = ODE((z, u) -> u * log(u^3); order = 1)
    u = jet(eq, T(0), T(1.0e-150), 1.0e-3, 20)
    v = jet(eq, big(0.0), big(1.0e-150), big(1.0e-3), 20)
    @test spread(u, v) <= 8
end

"The germ of a case in the type `T`; complex types get a complex germ."
function germ_in(::Type{T}, c::Case) where {T}
    turn(x) = T <: Complex ? T(x) * T(1 + im / 8) : T(x)
    return T(c.centre), map(turn, Tuple(c.state))
end

const hard_cases = [cases[1:6]..., cases[(end - 1):end]...]
function errors(c)
    z, state = germ_in(ComplexF64, c)
    reference = jet(problem(c), big(z), map(big, state), big(0.25), 30)
    return (tape = spread(jet(problem(c), z, state, 0.25, 30), reference), newton = spread(jet(opaque(c), z, state, 0.25, 30), reference))
end
# The Painlevé equations, a system, and every function. All other cases are
# compared exactly in `solutions.jl` and, in Float64, in `covariance.jl`. The
# scale 1/4 is inside every disc of convergence here.
# oracle: independent the same germ at 256 bits, and two unrelated algorithms
@testset "Tape and Newton agree: $(c.name)" for (c, result) in zip(hard_cases, side_by_side(errors, hard_cases))
    @test result.tape <= 8
    @test result.newton <= 32
end

end
