# Bäcklund transformations as `map` on an atlas: `map(Φ, A)` for a word Φ in the generators of the affine Weyl group of the equation.
#
#     PT_CAP_THREADS=12 scripts/cap julia --project=lib/Painleve examples/backlund.jl [rational|tronquee|surface]
#
# - rational: the n-th rational solution of P II to P VI goes to the (n+1)-th. The image is compared with the exact rational function in 256 bits at points of the box, with the
#   atlas built directly, by `compare`, and pole by pole. Most poles of the image are new: a denominator of Φ vanishes there and the first solution is regular.
# - tronquee: the solutions of P II with u ~ -α/z and a given exponentially small part go to those of α + 1, built from their own asymptotic series. And Hastings–McLeod goes to α = ±1.
# - surface: a solution of P VI at generic parameters with its sheets, against the surface built from the image of one exact state.
using PadeTaylor, Painleve, Printf

equation_of(A) = Painleve._equation_of(A)
# Defects over stated errors, in the worst overlap
worst(ds) = maximum(d -> d.defect / d.error, ds)
inner(b) = Box(0.98b.x0, 0.98b.x1, 0.98b.y0, 0.98b.y1)
# Each pole of one atlas is one of the other
function same_poles(B, C, box)
    p, q = [filter(f -> f.location in inner(box), poles(X)) for X in (B, C)]
    d = maximum(f -> Float64(minimum(g -> abs(f.location - g.location), q; init = Inf)), p; init = 0.0)
    return length(p) == length(q) && d < 1e-10, length(p), d
end
samples(b, n = 200) = [complex(b.x0 + (b.x1 - b.x0) * mod(k * 0.7548776662466927, 1), b.y0 + (b.y1 - b.y0) * mod(k * 0.5698402909980532, 1)) for k in 1:n]

function rational(name, a, c, exact, box)
    A, C = atlas(a), atlas(c) # in the coordinates that open the fixed singularities
    cover!(A, box)
    cover!(C, box)
    e = equation_of(C)
    Φ = Backlund(equation_of(A), e)
    t = @elapsed B = map(Φ, A)
    points = filter(z -> z in B, samples(box))
    errors = map(points) do z
        u = Complex{BigFloat}(first(Painleve._state(exact, e, z)))
        d = Float64(chordal(big.(homogeneous(B, z)), (u, one(u))))
        d, d / chordal_error_at(B, z)
    end
    ds = compare(B, C)
    ok, n, off = same_poles(B, C, box)
    old = count(f -> f.location in inner(box) && minimum(g -> abs(f.location - g.location), poles(A); init = Inf) < 1e-8, poles(B))
    @printf("%-14s %-30s %3d → %3d charts in %4.1f s; off the exact function by %.0e, true/stated %.2f; %4d overlaps with the direct atlas at most %.2f of stated; %2d poles, %2d of them new, off by %.0e\n",
        name, join(Φ.word, " "), length(A), length(B), t, maximum(first, errors), maximum(last, errors), length(ds), worst(ds), n, n - old, off)
    flush(stdout)
    return ok && length(points) == 200 && maximum(last, errors) <= 1 && all(d -> d.matches, ds) && all(d -> d.matches, defects(B))
end

function tronquee()
    box = Box(-5.0, 5.0, -5.0, 5.0)
    A, k = pii_tronquee(1 // 3, 0.5), 0.5
    cover!(A, box)
    Φ = Backlund(PII(1 // 3), PII(4 // 3))
    B = map(Φ, A)
    # Φ is u → -(u + a₁/p) with p ~ z/2, so the exponentially small part changes its sign.
    C = pii_tronquee(4 // 3, -k)
    cover!(C, box)
    ds = compare(B, C)
    ok, n, off = same_poles(B, C, box)
    @printf("P II, u ~ -α/z: %s, the multiplier %.1f to %.1f; %d overlaps with the atlas from the series at most %.2f of stated; %d poles off by %.0e\n", Φ, k, -k, length(ds), worst(ds), n, off)
    H = hastings_mcleod()
    cover!(H, box)
    for g in (:s0, :s1)
        Φ = Backlund(PII(0), g)
        B = map(Φ, H)
        α = first(equation_of(B).parameters)
        x = 30.0
        ok &= all(d -> d.matches, defects(B)) && abs(B(x) * x + α) < 1e-3 # u ~ -α/z
        @printf("Hastings–McLeod: %s; %d poles in place of %d; z u(z) = %.6f at z = 30\n", Φ, length(poles(B)), length(poles(H)), real(B(x)) * x)
    end
    return ok && all(d -> d.matches, ds)
end

function surface()
    e = PVI(1 // 7, -2 // 9, 3 // 11, 1 // 5)
    z, state = big(1 // 2), (Complex{Rational{BigInt}}(3 // 2, 1 // 3), Complex{Rational{BigInt}}(-1 // 5, 2 // 3))
    S = pvi_surface(e, z, state; turns = 1)
    Φ = Backlund(Roots(S.equation), :s2, :s0)
    t = @elapsed B = map(Φ, S)
    # The same word on the exact state in z. The square roots of the parameters are irrational, so the state is rounded in 256 bits.
    Ψ = Backlund(Roots(PVI(big.(float.(e.parameters))...)), :s2, :s0)
    u, v = Ψ(big(1 / 2), Complex{BigFloat}.(state))
    D = pvi_surface(Equation(target(Ψ)), z, (u, v); turns = 1)
    ds = [(w, compare(B.sheets[w], D.sheets[w])) for w in keys(D.sheets)]
    most = maximum(x -> worst(last(x)), ds)
    s = maximum(x -> x.defect / x.error, seams(B))
    n, m = [sum(length ∘ poles, values(X.sheets)) for X in (S, B)]
    @printf("P VI, generic: %s; %d sheets in %.1f s; %d overlaps with the surface built directly at most %.2f of stated; seams at most %.2f; %d poles become %d\n",
        join(Φ.word, " "), length(B), t, sum(length ∘ last, ds), most, s, n, m)
    return most <= 1 && s <= 1
end

function main(parts = ("rational", "tronquee", "surface"))
    setprecision(BigFloat, 256) do
        b, l, a, c = Box(-4.0, 4.0, -4.0, 4.0), Box(-2.0, 2.0, -3.0, 3.0), 1 // 3, 1 // 5
        jobs = []
        "rational" in parts && append!(jobs, [
            () -> rational("P II", pii_rational(5), pii_rational(6), rational_pii(6), b),
            () -> rational("P III", piii_rational(2, a), piii_rational(3, a), rational_piii(3, a), l),
            () -> rational("P IV, Hermite", piv_hermite(2, 2), piv_hermite(2, 3), rational_piv_hermite(2, 3), b),
            () -> rational("P IV, Okamoto", piv_okamoto(1), piv_okamoto(2), rational_piv_okamoto(2), b),
            () -> rational("P V", pv_rational(2, a), pv_rational(3, a), rational_pv(3, a), l),
            () -> rational("P VI", pvi_rational(2, a, c), pvi_rational(3, a, c), rational_pvi(3, a, c), l)])
        "tronquee" in parts && push!(jobs, tronquee)
        "surface" in parts && push!(jobs, surface)
        ok = fetch.([Threads.@spawn(job()) for job in jobs])
        all(ok) || error("Parts $(findall(!, ok)) failed.")
    end
end
abspath(PROGRAM_FILE) == @__FILE__() && main((isempty(ARGS) ? () : (ARGS,))...)
