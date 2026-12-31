# The same recurrences in floating point, against exact rational arithmetic, and
# in other fields.
module SeriesAccuracy

# Glue code runs once, so it is interpreted and not compiled.
Base.Experimental.@compiler_options compile = min optimize = 0 infer = false

using PadeTaylor, Test
using ..Types

exactly(T, x) = T <: Complex ? Complex(Rational{BigInt}(real(x)), Rational{BigInt}(imag(x))) : Rational{BigInt}(x)
modulus(x) = Rational{BigInt}(abs(big(x))) # rounding this is harmless: it only sets a tolerance

"Largest error of `computed` in units of `(k+1) u majorant_k`."
function worst(computed::Series{T}, reference, majorant) where {T}
    u = Rational{BigInt}(eps(real(T))) / 2
    return Float64(maximum(modulus(exactly(T, computed[k]) - reference[k]) / ((k + 1) * u * majorant[k]) for k in 0:order(computed)))
end

# A recurrence cannot be more accurate than its data: relative perturbations u of
# the coefficients move the result by u times the same function of the moduli.
# That majorant is computed exactly, and "agreement to rounding" means an error
# of at most 4 (k+1) u majorant_k: three roundings per step and one to spare.
#
# Checked against the same operation on the same binary fractions in rational arithmetic.
@testset "Rounding errors in $T" for T in (Float64, ComplexF64, BigFloat, Complex{BigFloat})
    n = 40
    wave(k, s) = T <: Complex ? T(cos(big(s) * k) + im * sin(big(3) * k + s)) : T(cos(big(s) * k))
    a = Series([k == 0 ? T(1) : wave(k, 5) / 2^k for k in 0:n])
    b = Series([k == 0 ? T(2) : wave(k, 7) / 2^k for k in 0:n])
    z = Series([k == 0 ? T(0) : wave(k, 4) / 2^k for k in 0:n])
    A, B, Z = (Series(map(x -> exactly(T, x), collect(s))) for s in (a, b, z))
    ā, b̄, z̄ = (Series(map(modulus, collect(s))) for s in (A, B, Z))
    ã, b̃ = 2ā[0] - ā, 2b̄[0] - b̄ # |a₀| - |a₁| t - …
    @test worst(a * b, A * B, ā * b̄) <= 4
    @test worst(a^2, A^2, ā^2) <= 4
    @test worst(exp(z), exp(Z), exp(z̄)) <= 4
    @test worst(rescale(a, T(3) / 7), rescale(A, exactly(T, T(3) / 7)), rescale(ā, 1)) <= 4
    T === Float64 || continue # the other recurrences run the same sums
    @test worst(a / b, A / B, ā / b̃) <= 4
    @test worst(inv(b), inv(B), inv(b̃)) <= 4
    @test worst(sqrt(a), sqrt(A), ã^(-1 // 2)) <= 4
    @test worst(a^0.75, A^(3 // 4), ã^(-3 // 4)) <= 4
    @test worst(log(a), log(A), 1 - log(ã)) <= 4
    @test worst(sin(z), sin(Z), 1 + sinh(z̄)) <= 4
    @test worst(cos(z), cos(Z), 1 + cosh(z̄) + sinh(z̄)) <= 4
    @test worst(tan(z), tan(Z), 1 + tan(z̄)) <= 4
    @test worst(tanh(z), tanh(Z), 1 + tan(z̄)) <= 4
end

# Checked against addition theorems, evaluated at 512 bits by MPFR.
@testset "Leading coefficients that are not zero" begin
    t = Series([k == 1 ? 1.0 : 0.0 for k in 0:20])
    s = 0.7
    σ, γ, ε = setprecision(() -> (sin(big(s)), cos(big(s)), exp(big(s))), 512)
    close(f, g) = all(abs(f[k] - g(k)) <= 4(k + 1) * eps() / factorial(k) for k in 0:20)
    @test close(exp(s + t), k -> ε / factorial(k))
    @test close(sin(s + t), k -> (σ, γ, -σ, -γ)[k % 4 + 1] / factorial(k))
    @test close(cos(s + t), k -> (γ, -σ, -γ, σ)[k % 4 + 1] / factorial(k))
    @test tan(s + t)[1] ≈ 1 / γ^2 && tanh(s + t)[1] ≈ 1 / cosh(big(s))^2
    @test asin(s + t)[1] ≈ 1 / sqrt(1 - big(s)^2) && atan(s + t)[1] ≈ 1 / (1 + big(s)^2)
    @test exp(im * s + t)[3] ≈ cis(s) / 6
end

# Powers of two change exponents only, so nothing is rounded or lost.
@testset "Rescaling over the whole exponent range" begin
    a = Series([1 / (k + 1) for k in 0:60])
    b = rescale(a, 2.0^-17)
    @test all(b[k] === ldexp(a[k], -17k) for k in 0:60)
    # λ^k alone overflows; the products do not
    c = Series([ldexp(1.0, -16k) for k in 0:60])
    @test isinf((2.0^30)^60) && all(rescale(c, 2.0^30)[k] === ldexp(1.0, 14k) for k in 0:60)
    @test rescale(rescale(a, 1.0e-5), 1.0e5)[60] ≈ a[60]
    @test rescale(a, 0.0) == Series([k == 0 ? 1.0 : 0.0 for k in 0:60])
end

# A field of characteristic p > n satisfies every recurrence.
@testset "A finite field" begin
    F = GF{10007}
    q(r::Rational) = F(numerator(r)) / F(denominator(r))
    a = Series([big(k == 0 ? 1 : k^2 + 3) // (k + 1) for k in 0:30])
    z = Series([big(k == 0 ? 0 : k^2 + 3) // (k + 1) for k in 0:30])
    reduce(s) = Series([F(mod(numerator(c), 10007)) / F(mod(denominator(c), 10007)) for c in s])
    α, ζ = reduce(a), reduce(z)
    for f in (sqrt, s -> s^3 / (1 + s))
        @test f(α) == reduce(f(a))
    end
    for f in (exp, tan, reversion)
        @test f(ζ) == reduce(f(z))
    end
    @test compose(α, ζ) == reduce(compose(a, z))
    @test_throws PadeTaylor.NotRepresentable exp(α)
end

# Products of Gaussian rationals.
@testset "Gaussian rationals" begin
    t = Series([0, 1, 0, 0, 0, 0] .// big(1))
    i = Complex(big(0) // 1, big(1) // 1)
    @test exp(i * t) == cos(t) + i * sin(t)
    @test sqrt((3 + 4i) * (1 + t))[0] == 2 + i
    @test ((1 + i * t)^(1 // 2))^2 == 1 + i * t
end

@testset "Exponent, scaling and cancellation edge cases" begin
    # Complex exponents on real series throw NotRepresentable, non-finite throw DomainError.
    @test_throws PadeTaylor.NotRepresentable Series([1.0, 2.0])^(0.5 + 1.0im)
    @test_throws PadeTaylor.NotRepresentable Series([big(1) // 1, big(2) // 1])^(1 + 1im)
    @test_throws DomainError Series([1.0, 1.0])^Inf
    @test_throws DomainError Series([1.0, 1.0])^NaN
    # Large float integers and large-numerator rational exponents do not overflow Int64.
    s_big = Series([1.0, 1.0e-25, 0.0])^(1.0e20)
    @test s_big[0] == 1.0 && isapprox(s_big[1], 1.0e-5; rtol = 1.0e-10)
    r = (typemax(Int64) - 5) // 3
    s_r = Series([big(1) // 1, big(1) // 1, big(0) // 1])^r
    @test s_r[1] == Rational{BigInt}(r) && s_r[2] == Rational{BigInt}(r) * (Rational{BigInt}(r) - 1) // 2
    # Complex{BigFloat} convolution cancels per term without losing small real parts.
    a = [Complex(big(1.0e100), big(1.0e100)), Complex(big(1.0), big(0.0))]
    b = [Complex(big(1.0), big(0.0)), Complex(big(1.0e100), big(1.0e100))]
    @test real(PadeTaylor.mulcoeff(a, b, 1)) == big(1.0)
    # Rescaling preserves subnormal accuracy and avoids overflow near floatmax.
    @test rescale(Series([1.0, 2.0^-1074]), 1.5 * 2.0^100)[1] ≈ Float64(big(2.0)^-1074 * big(1.5) * big(2.0)^100)
    @test rescale(Series([1.0 + 0im, 1.5e308 + 1.5e308im]), 1.0e-10 * (1.0 + 1.0im))[1] ≈ 3.0e298im
    # Reversion scales out tiny leading coefficients instead of overflowing r^k.
    rev = reversion(Series([0.0, 1.0e-100, 1.0e-250, 0.0, 0.0, 0.0]))
    @test all(isfinite, rev) && rev[4] ≈ -5.0e-50
end

end
