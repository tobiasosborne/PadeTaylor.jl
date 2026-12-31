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
    state, reference, defect = setprecision(BigFloat, 400) do
        state, ζ, c = germ(typeof(z), z)
        state, taylor(ζ, c, 40) .* big(0.5) .^ (0:40), abs(taylor(ζ, c, 1)[2] - state[2])
    end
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

# The unit of `u` comes from its first coefficients. Were it 2^-99, the size of
# u(0), the powers of u would overflow although no coefficient of the jet does.
# oracle: independent the same germ at 256 bits, where there are no units
@testset "A small value and a large slope" begin
    eq = ODE((z, u) -> 1 + u^60; order = 1)
    @test spread(jet(eq, 0.0, 1.0e-30, 0.5, 60), jet(eq, big(0.0), big(1.0e-30), big(0.5), 60)) <= 8
end

# A square root takes one factor of two into its unit when the unit of its operand
# is odd, as for 1.5625 and 6.25.
# oracle: exact u′ = √u has the solution (√u₀ + z/2)², and nothing here rounds
@testset "Square roots of both parities: $r" for r in (1.25, 1.5, 2.5, 3.5, 0.625)
    @test jet(ODE((z, u) -> sqrt(u); order = 1), 0.0, r^2, 0.5, 6) == Series([r^2, r / 2, 1 / 16, 0, 0, 0, 0])
end

# Irrational constants stay symbolic until the precision is known, also in sums
# and products with others, and nodes that differ only in one stay apart.
# oracle: independent the value of the right-hand side by MPFR
@testset "Irrational constants at 256 bits" begin
    u₀ = big(0.75)
    for f in ((z, u) -> (u + π) + 2, (z, u) -> (3 + π * u) * ℯ, (z, u) -> 1 / (ℯ * u) - π, (z, u) -> sin(π * u) + 2 * sin(ℯ * u), (z, u) -> u^π - u^ℯ)
        u = jet(ODE(f; order = 1), big(0.0), u₀, big(1.0), 1)
        @test abs(u[1] - f(big(0.0), u₀)) <= 16 * eps(big(1.0))
    end
end

"Taylor coefficients of `f` about `c` by Cauchy's integral on a circle of radius `r`."
function cauchy(f, c, r, n)
    N = 64
    values = [f(c + r * cispi(2j / N)) for j in 0:(N - 1)]
    return [sum(values[j + 1] * cispi(-2j * k / N) for j in 0:(N - 1)) / N for k in 0:n]
end
const others = [exp2, exp10, expm1, log1p, log2, log10, sec, csc, cot, sech, csch, coth, acos, asin, atan]
# oracle: independent Cauchy's integral over the functions of `Base`
@testset "Functions defined by others: $f" for (i, f) in enumerate(others)
    c, r = 0.4 + 0.1im, 0.125
    reference = cauchy(f, c, r, 9)
    for rhs in ((z, u) -> others[i](z), Opaque((z, u) -> others[i](z)))
        u = jet(ODE(rhs; order = 1), c, 0.0im, r, 10)
        @test maximum(k -> abs(u[k] * k / r - reference[k]), 1:10) <= 1.0e-13 * maximum(abs, reference)
    end
end

# On a cut, √(1 - u²) has the sign of one side and `asin(u)` that of the other.
# oracle: law `Series.asin_spec`: sin(asin(u)) = u
@testset "Inverse sine on its branch cuts: $u₀" for u₀ in (2.0 + 0im, -2.0 + 0im, complex(2.0, -0.0), complex(-3.0, -0.0))
    for rhs in ((z, u) -> asin(u), Opaque((z, u) -> asin(u)))
        u = jet(ODE(rhs; order = 1), 0.0im, u₀, 0.25, 12)
        @test sin(4 * derivative(u)) ≈ Series(u[0:11])
    end
end

# oracle: exact sign of IEEE zero in the supplied germ
@testset "Signed zero survives workspace output" begin
    p = ODE((z, u) -> zero(u); order = 1)
    ws = JetWorkspace(p, Float64, 2)
    @test jet!(ws, 0.0, -0.0, 1.0)[0] === -0.0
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
