"""
    named_solutions()

The list of the solutions that the library hands out by name, each with its equation and the condition that defines it. All are called in the same way: the
parameters of the solution, and then as keywords the number type `T` (`Float64` or `BigFloat`), the tolerance `tol` of reads on the sphere, and the
`kernel`. Each returns a function of a real or complex argument, a [`Transcendent`](@ref), except those of P VI by Picard, by Hitchin and the algebraic ones, which
come with an atlas for every sheet. `?name` in the REPL says more.

    u = hastings_mcleod()
    u(-3.2), u'(-3.2), u(1.0 + 2im)
    cover!(u, Box(-10.0, 10.0, -10.0, 10.0))
    poles(u)

[`painleve`](@ref) gives the solution with any initial data.
"""
named_solutions() = NamedSolutions([
    ("pi_tritronquee()", "u″ = 6u² - z", "u ~ -√(z/6) in the sector |arg z| < 4π/5"),
    ("pi_tronquee(s)", "u″ = 6u² - z", "u ~ +√(z/6) as z → +∞, with the Stokes multiplier s"),
    ("pii_tronquee(α, k)", "P II(α)", "u ~ -α/z as z → +∞, and k Ai(z)"),
    ("pii_tronquee_left(α, h)", "P II(α)", "u ~ √(-z/2) as z → -∞, and h times the decaying exponential"),
    ("piv_tronquee(α, β, h)", "P IV(α, β)", "u ~ -2z, -2z/3 or ±√(-β/2)/z, and h times the decaying exponential"),
    ("hastings_mcleod()", "q″ = xq + 2q³", "q ~ Ai(x) as x → +∞, q ~ √(-x/2) as x → -∞"),
    ("ablowitz_segur(k)", "q″ = xq + 2q³", "q ~ k Ai(x) as x → +∞, 0 < |k| < 1"),
    ("pii_airy(k)", "q″ = xq + 2q³", "q ~ k Ai(x) as x → +∞, any real k, along the real axis"),
    ("airy_edge(E)", "q″ = xq + 2q³", "q ~ √(1 + exp(E)) Ai(x) as x → +∞, along the real axis"),
    ("pii_rational(n)", "P II(n)", "rational"),
    ("piii_rational(n, v)", "P III(4(v+n), 4(n-v), 4, -4)", "rational, in ζ = log z"),
    ("piv_hermite(m, n)", "P IV(2m+n+1, -2n²)", "rational, from generalised Hermite polynomials"),
    ("piv_okamoto(n)", "P IV(2n+2, -2/9)", "rational with u ~ -2z/3"),
    ("pv_rational(n, s)", "P V(s²/2, -(s-n)²/2, n, -1/2)", "rational, in ζ = log z"),
    ("pvi_rational(n, a, b)", "P VI", "rational, in ζ = log(z/(1-z))"),
    ("pii_classical(n)", "P II(n - 1/2)", "by Airy functions"),
    ("piii_classical(n, ν)", "P III", "by Bessel functions, in ζ = log z"),
    ("piv_classical(n, ν)", "P IV", "by parabolic cylinder functions"),
    ("pv_classical(n, a, b)", "P V", "by Kummer's functions, in ζ = log z"),
    ("pvi_classical(n, a₀, a₃, a₄)", "P VI", "by Gauss's hypergeometric functions, in ζ = log(z/(1-z))"),
    ("pvi_picard(a, b)", "P VI(0, 0, 0, 1/2)", "℘(a + bτ) for the periods 1 and τ, z = λ(τ), with its sheets"),
    ("pvi_hitchin(a, b)", "P VI(1/8, -1/8, 1/8, 3/8)", "by ℘, ℘′ and ζ at a + bτ, z = λ(τ), with its sheets"),
    ("pvi_algebraic(name)", "P VI", "algebraic, by name, with all its branches: :root, :tetrahedral, :octahedral, :dubrovin_mazzocco, :klein"),
    ("pvi_algebraic(group, n)", "P VI", "algebraic, with the monodromy group :tetrahedral (n ≤ 4), :octahedral (11) or :icosahedral (42): pvi_finite(group)"),
    ("tracy_widom(β)", "(log F₂)′ = q′² - xq² - q⁴", "F → 1 as x → +∞: the distribution function of the largest eigenvalue, β = 1, 2 or 4, with its density F', ccdf, quantile, mean, var")])

struct NamedSolutions <: AbstractVector{NTuple{3, String}}
    rows::Vector{NTuple{3, String}}
end
Base.size(t::NamedSolutions) = size(t.rows)
Base.getindex(t::NamedSolutions, i::Int) = t.rows[i]
function Base.show(io::IO, ::MIME"text/plain", t::NamedSolutions)
    w = ntuple(k -> maximum(r -> textwidth(r[k]), t.rows), 2)
    print(io, length(t), " named solutions")
    for r in t.rows
        print(io, "\n  ", rpad(r[1], w[1] + 2), rpad(r[2], w[2] + 2), r[3])
    end
end
