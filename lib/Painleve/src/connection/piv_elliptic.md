# The marked elliptic lattice of PIV

Use the quartic convention of
[Shimomura, §2](https://arxiv.org/abs/2410.20347), λ=exp(iφ),
0<|φ|<π/4. The integral curves have

    r² = p⁴+4λp³+4λ²p²+4λ³A p,

and periods Ω=∮dp/r, actions J=∮(r/p) dp. Scaling out λ
multiplies the normalized periods by 1/λ, actions by λ². We
compute the two marked cycles from convergent hypergeometric
series instead of contour quadrature.

## Picard–Fuchs equation and initial data

In normalized variables write P=p(p(p+2)²+4A), r²=P. Then
J′(A)=2Ω, J″(A)=−4∮p dp/r³, by differentiating off the cuts.
The differential with numerator

    −4A(8−27A)p−6P²/p = R′P−RP′/2,
    R=−3p⁴−18p³−32p²+(6A−16)p

and denominator r³ is exact, namely d(R/r). Here primes on
polynomials denote p derivatives. Thus A(8−27A)J″=6J.
Put z=27A/8, F(z)=₂F₁(1/3,2/3;1;z). Differentiating gives
the Gauss equation for Ω. The normalized a-period is finite
at A=0 and the b-period is finite at A=8/27. The limiting
double roots at 0 and −2/3 give respectively −πi and π√3
by integrating dp/r about the short cuts, with the orientations
of Fig. 2.1. The signs also follow from J_b(0)=−4, Im(b/a)>0
and their Corollary 8.10. Since the regular Gauss solution at
each endpoint is unique up to scale,

    a=−iπ F(z)/λ,          b=π√3 F(1−z)/λ.

Integrating from the endpoint where each action vanishes gives

    J_a=−9πi λ² A(1−z) F′(z),
    J_b=9π√3 λ² (A−8/27) z F′(1−z).

Both satisfy dJ/dA=2λ³ Ω. Their Legendre relation is
a J_b−b J_a=4πiλ.

## Enclosures

Use the smaller of z and 1−z by modulus, denoted x. The power
series at zero and the zero-balanced Gauss continuation at one are

    F(x)=Σ cₙ xⁿ,
    F(1−x)=(√3/(2π)) Σ cₙ (dₙ−log x) xⁿ,
    c₀=1, cₙ₊₁/cₙ=(3n+1)(3n+2)/(9(n+1)²),
    d₀=3 log 3, dₙ₊₁−dₙ=2/(n+1)−3/(3n+1)−3/(3n+2).

The constants follow from the triplication and reflection formulas
for Γ in the continuation formula. In particular 0<cₙ≤1 and
dₙ=2ψ(n+1)−ψ(n+1/3)−ψ(n+2/3) is positive by monotonicity of
the digamma and decreasing by the recurrence. For both power
series with coefficients cₙ and cₙ dₙ use the common tail bound
4ρ^(N−1)(N+1)/(1−ρ)² at ρ=|x|<4/5, also covering their first
derivatives after retaining indices below N. Only then multiply
by the logarithm and differentiate the product.

Use the frozen inverse Jacobian contraction of
[pii_elliptic.md](pii_elliptic.md), now with the two complex
derivatives 2λ³a and 2λ³b. The real parts of both actions vanish
at the resulting point. The uniqueness in §8 of the cited paper
identifies A. A separate numerical check of the marking evaluates
℘(b/3)=λ²/3 and ℘′(b/3)=−λ³A, so this is a pole of residue −1
of p(s)=λ³ A/(℘(s)−λ²/3).
