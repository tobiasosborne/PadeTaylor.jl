# A jet in each coordinate solves the equation written out in DLMF 32.2, exactly.
const Q = Rational{BigInt}
const CQ = Complex{Q}
dlmf(::Equation{1}, z, u, p) = 6u^2 + z
dlmf(e::Equation{2}, z, u, p) = 2u^3 + z * u + parameters(e)[1]
dlmf(e::Equation{4}, z, u, p) = ((α, β) = parameters(e); p^2 / (2u) + 3u^3 / 2 + 4z * u^2 + 2 * (z^2 - α) * u + β / u)
dlmf(e::Equation{3}, z, u, p) = ((α, β, γ, δ) = parameters(e); p^2 / u - p / z + (α * u^2 + β) / z + γ * u^3 + δ / u)
dlmf(e::Equation{5}, z, u, p) = ((α, β, γ, δ) = parameters(e);
    (1 / (2u) + 1 / (u - 1)) * p^2 - p / z + (u - 1)^2 / z^2 * (α * u + β / u) + γ * u / z + δ * u * (u + 1) / (u - 1))
dlmf(e::Equation{6}, z, u, p) = ((α, β, γ, δ) = parameters(e);
    (1 / u + 1 / (u - 1) + 1 / (u - z)) * p^2 / 2 - (1 / z + 1 / (z - 1) + 1 / (u - z)) * p +
        u * (u - 1) * (u - z) / (z^2 * (z - 1)^2) * (α + β * z / u^2 + γ * (z - 1) / (u - 1)^2 + δ * z * (z - 1) / (u - z)^2))

vanishes(s) = all(iszero, s)
@testset "$e over $T" for T in (Q, CQ), e in let i = T <: Complex ? im : 0
            a, b, c, d = 1 // 2 + 2i, -2 // 3 + i, big(3) // 4, -5 // 7 + i
            (PI(), PII(a), PIII(a, b, c, d), PIV(a, b), PV(a, b, c, d), PVI(a, b, c, d))
        end, c in (Direct(), Exponential(), Logistic())
    c isa Painleve.allowed(Val(findfirst(==(label(e)), ["I", "II", "III", "IV", "V", "VI"]))) || continue
    f = incoordinate(e, c)
    # exp is rational only at 0, where z = 1 is singular for P VI
    c isa Exponential && f isa Equation{6} && continue
    ζ₀ = c isa Direct ? T(2 // 3) : zero(T)
    n = 14
    u = jet(ODE(f), ζ₀, (T(3 // 2), T(-1 // 5)), 1 // 2, n)
    @test vanishes(residual(f, u, ζ₀, 1 // 2))
    ζ = Painleve.variable(T, ζ₀, 1 // 2, n)
    z = position(c, ζ)
    ddz(s) = derivative(s) / derivative(z)
    @test vanishes(ddz(ddz(u)) - dlmf(e, z, u, ddz(u)))
end

@testset "P VI in the exponential coordinate" begin
    p = (1 // 2, -2 // 3, 3 // 4, -5 // 7)
    a, b = PVI(p...), PVI(p...; coordinate = Exponential())
    z, s = 0.3 + 0.2im, (1.7 - 0.4im, 0.6 + 0.1im)
    ζ, t = transport(s, z, Direct() => Exponential())
    u, v = jet(ODE(a), z, s, 0.05, 30), jet(ODE(b), ζ, t, 0.05, 30)
    @test u(0.5) ≈ v((log(z + 0.025) - ζ) / 0.05) rtol = 1e-13
end

@testset "Equation identity across makers" begin
    @test ODE(PI()).rhs.f == PI()
    @test PII(1) == PII(1//1)
    @test PII(1) != PII(-1)
    @test PIII(1,2,3,4) != PV(1,2,3,4)
    @test PV(1,2,3,4) != PV(1,2,3,4;coordinate=Exponential())
end
