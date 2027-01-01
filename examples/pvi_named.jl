# Target R2: named solutions of Painlevé VI on their Riemann surfaces. Each atlas gets the value and the derivative at one point and the
# parameters. Everything else comes from continuation: the values on all sheets, and for an algebraic solution how many branches it
# has and how they are connected.
#
#     PT_CAP_THREADS=32 scripts/cap julia --gcthreads=8 --project=lib/Painleve examples/pvi_named.jl
#
# - Algebraic solutions with a parametrisation (z(s), u(s)), which satisfies the equation identically. The branches over z are the values of u at the
#   roots s of z(s) = z. The cycles about 0, 1 and ∞ are the multiplicities of the zeros of z, z - 1 and 1/z, from exact factorisation.
# - Picard's and Hitchin's solutions at points (a, b) of finite order. A turn about 0 takes (a, b) to (a + 2b, b), one about 1 to (a, b - 2a), and
#   (a, b) and (-a, -b) are the same modulo 1. So the branches are an orbit of pairs of fractions.
# - Hitchin's solution at generic (a, b), against its closed form on all sheets of at most two turns.
using PadeTaylor, Painleve, Printf
import Nemo

rounded(x) = complex(BigFloat(Nemo.midpoint(real(x))), BigFloat(Nemo.midpoint(imag(x))))
cycles(p) = sort!(reduce(vcat, [fill(Int(m), Nemo.degree(g)) for (g, m) in Nemo.factor(p)]; init=Int[]); rev=true)
points(n) = [3 * sqrt(k / n) * cispi(k * 0.7639320225002103) for k in 1:n]

# The cycles of z(s) over 0, 1 and ∞. The point s = ∞ takes what is missing to the degree.
function exact_cycles(z)
    p, q = numerator(z), denominator(z)
    n = max(Nemo.degree(p), Nemo.degree(q))
    return map((p, p - q, q)) do f
        c = cycles(f)
        sum(c) < n && push!(c, n - sum(c))
        sort!(c; rev=true)
    end
end

function algebraic(name)
    p = pvi_parametrisation(name)
    t = @elapsed S = pvi_algebraic(name)
    b = branching(S)
    zero, one, infinity = exact_cycles(p.z)
    ok = iszero(pvi_residual(p)) && (b.zero, b.one, b.infinity) == (zero, one, infinity)
    # Every branch at 40 points against the roots, each used once
    R, _ = Nemo.polynomial_ring(Nemo.AcbField(256), "s")
    d = e = 0.0
    for z in points(40)
        w = Nemo.AcbField(256)(real(z), imag(z))
        s = Nemo.roots(R(numerator(p.z)) - w * R(denominator(p.z)); target = 200)
        exact = [rounded(Nemo.evaluate(R(numerator(p.u)), x) / Nemo.evaluate(R(denominator(p.u)), x)) for x in s]
        for i in 1:length(S)
            h = big.(homogeneous(S, z; branch=i))
            k = argmin(u -> chordal(h, (u, Base.one(u))), exact)
            x = Float64(chordal(h, (k, Base.one(k))))
            d, e = max(d, x), max(e, x / Float64(chordal_error_at(S, z; branch=i)))
            filter!(!=(k), exact)
        end
        ok &= isempty(exact)
    end
    @printf("%-20s %2d branches, cycles %s %s %s, genus %d, %4d charts in %4.1f s; cycles and branches as in the parametrisation: %s; reads %.1e, true/stated %.2f\n",
        name, length(S), b.zero, b.one, b.infinity, b.genus, sum(length, values(S.surface.sheets)), t, ok, d, e)
    flush(stdout)
    return ok
end

# The closed forms from Arb's ℘ and ζ, which share nothing with the library
function closed(a, b, τ, hitchin)
    K = Nemo.AcbField(640)
    acb(x) = K(BigFloat(real(x)), BigFloat(imag(x)))
    t, w = acb(τ), acb(a) + acb(b) * acb(τ)
    ℘(x) = Nemo.weierstrass_p(x, t)
    X, e₁, e₂ = ℘(w), ℘(K(1) / 2), ℘(t / 2)
    if hitchin
        # ζ(w) - aη₁ - bη₂ = θ₁′/θ₁(w) + 2πib
        h = K(Nemo.ArbField(640)(big(2.0)^-100))
        θ(x) = Nemo.jacobi_theta(x, t)[1]
        slope = (8 * (θ(w + h) - θ(w - h)) - (θ(w + 2h) - θ(w - 2h))) / (12h)
        X += Nemo.weierstrass_p_prime(w, t) / (2 * (slope / θ(w) + 2 * Nemo.const_pi(K) * K(0, 1) * acb(b)))
    end
    return rounded(X - e₂), rounded(e₁ - e₂)
end

fraction(x) = mod(x, 1)
class((a, b)) = min((fraction(a), fraction(b)), (fraction(-a), fraction(-b)))
function torsion(f, a, b)
    t = @elapsed S = f(a, b)
    orbit, loops = [class((a, b))], (Int[], Int[])
    i = 1
    while i <= length(orbit)
        x, y = orbit[i]
        for (l, p) in zip(loops, ((x + 2y, y), (x, y - 2x)))
            j = findfirst(==(class(p)), orbit)
            isnothing(j) && (push!(orbit, class(p)); j = length(orbit))
            push!(l, j)
        end
        i += 1
    end
    c = branching(S)
    ok = S.loops == loops # both number the branches as they come
    d = e = 0.0
    for z in points(20), i in 1:length(S)
        τ = locate(Modular(), big(z))
        x = Float64(chordal(big.(homogeneous(S, z; branch=i)), closed(orbit[i]..., τ, f === pvi_hitchin)))
        d, e = max(d, x), max(e, x / Float64(chordal_error_at(S, z; branch=i)))
    end
    @printf("%-11s (%s, %s) %3d branches, cycles %s %s %s, genus %d, %5d charts in %4.1f s; permutations as in the orbit: %s; reads %.1e, true/stated %.2f\n",
        f, a, b, length(S), c.zero, c.one, c.infinity, c.genus, sum(length, values(S.surface.sheets)), t, ok, d, e)
    flush(stdout)
    return ok
end

function generic(a, b)
    t = @elapsed S = pvi_hitchin(a, b; turns=2)
    d = e = 0.0
    n = 0
    for z in points(20), w in keys(S.sheets)
        τ = turn(Modular(), locate(Modular(), big(z)), w.letters)
        x = Float64(chordal(big.(homogeneous(S, z; sheet=w)), closed(a, b, τ, true)))
        d, e, n = max(d, x), max(e, x / Float64(chordal_error_at(S, z; sheet=w))), n + 1
    end
    @printf("pvi_hitchin at generic (a, b): %d sheets, %d charts in %.1f s; %d reads %.1e, true/stated %.2f; largest defect/stated between sheets %.2f\n",
        length(S), sum(length, values(S.sheets)), t, n, d, e, maximum(x -> x.defect / x.error, seams(S)))
end

function main()
    ok = [map(algebraic, (:root, :tetrahedral, :octahedral, :dubrovin_mazzocco, :klein))...]
    for (a, b) in ((1 // 3, 0 // 1), (1 // 4, 1 // 4), (1 // 5, 2 // 5), (1 // 7, 3 // 7)), f in (pvi_picard, pvi_hitchin)
        push!(ok, torsion(f, a, b))
    end
    generic(0.37 + 0.21im, 0.23 - 0.34im)
    all(ok) || error("Some branches are not connected as they should be.")
end
abspath(PROGRAM_FILE) == @__FILE__() && main()
