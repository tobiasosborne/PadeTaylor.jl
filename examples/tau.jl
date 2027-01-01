# Target L1: τ functions and Hamiltonians as atlases. `tau(A)` is made from an atlas A of a solution u, with (log τ)′ = H, Okamoto's Hamiltonian, and crosses
# the poles of u as simple zeros.
#
#     PT_CAP_THREADS=16 scripts/cap julia --gcthreads=4 --project=lib/Painleve examples/tau.jl [parts: rational algebraic matrix first]
#
# - rational: for a rational solution H is a rational function, exactly P′/P + g, where P is a Yablonskii–Vorob'ev, Okamoto or Umemura polynomial and g has no
#   poles but the fixed singularities. The zeros of τ have to be the roots of P, H is read against the exact function, and τ against P exp(∫g).
# - algebraic: on a solution of P VI with a parametrisation by s, H dz is a rational form in s with simple poles, so τ = Π (s - sᵢ)^eᵢ with the residues eᵢ.
# - matrix: F₂ and F₁ of Tracy and Widom, against the Fredholm determinant of the Airy kernel at complex points and the published moments. The same for the
#   determinant of 1 - k²K, which belongs to the solutions of Ablowitz and Segur.
# - first: τ of the tritronquée of P I, whose zeros have to be the poles of u, all of them.
using PadeTaylor, Painleve, Printf
using Painleve: density, Roots, time, hamiltonian
using PadeTaylor: homogeneous, chordal_error_at, chordal
import Nemo
include("oracles/airy_fredholm.jl")

number(x) = complex(BigFloat(Nemo.midpoint(real(x))), BigFloat(Nemo.midpoint(imag(x))))
ball(z) = Nemo.AcbField(320)(BigFloat(real(z)), BigFloat(imag(z)))
at(f, z) = number(Nemo.evaluate(numerator(f), ball(z)) / Nemo.evaluate(denominator(f), ball(z)))
derivative(f) = (p = numerator(f); q = denominator(f); (Nemo.derivative(p) * q - p * Nemo.derivative(q)) // q^2)
# H of u(z) as a rational function of z. All the square roots of the parameters are rational here.
function exact_density(e, u, z, v)
    r = Roots(incoordinate(e, Direct()))
    Q(x) = Nemo.QQ(Rational{BigInt}(x))
    r = typeof(r).name.wrapper{Painleve.kind(r)}(Tuple(Rational{BigInt}.(r.a)), Tuple(Rational{BigInt}.(r.scale)), Direct())
    return density(r, z, (u, v))
end
function rational(name, A, s, L; off=0)
    e = Painleve._equation_of(A)
    c = coordinate(e)
    z = Nemo.gen(parent(numerator(s.value))) // 1
    H = exact_density(e, s.value, z, derivative(s.value))
    # The part of the denominator away from the fixed singularities
    P = denominator(H)
    for x in (0, 1)
        while c !== Direct() && iszero(Nemo.evaluate(P, Nemo.QQ(x)))
            P = Nemo.divexact(P, Nemo.gen(parent(P)) - x)
        end
    end
    g = H - Nemo.derivative(P) // P
    fixed = all(f -> Nemo.degree(f[1]) == 1 && Nemo.evaluate(f[1], Nemo.QQ(0)) in (0, -1), Nemo.factor(denominator(g)))
    box = c isa Direct ? Box(-L, L, -L, L) : Box(-L, L, -3.0, 3.0)
    cover!(A, box)
    t = @elapsed T = tau(A; at=complex(0.5L))
    # Zeros
    exact = [locate(c, number(x)) for x in isolate_roots(P)]
    found = zeros(T)
    d = maximum(f -> Float64(minimum(x -> abs(big(f.location) - x), exact; init = big(Inf))), found; init = 0.0)
    missed = count(x -> x in box && minimum(f -> abs(big(f.location) - x), found; init = big(Inf)) > 1e-10, exact)
    # H and τ at points, τ through P and the integral of g by Gauss over a path of short pieces
    points = filter(x -> x in T, [complex(L * (2mod(k * 0.7548776662466927, 1) - 1), (c isa Direct ? L : 3.0) * (2mod(k * 0.5698402909980532, 1) - 1)) for k in 1:60])
    K = hamiltonian(T)
    zof(ζ) = position(c, big(ζ))
    h = maximum(x -> Float64(chordal(big.(homogeneous(K, x)), (at(H, zof(x)) * speed(c, zof(x)), one(big(1.0))))) / chordal_error_at(K, x), points)
    hd = maximum(x -> Float64(chordal(big.(homogeneous(K, x)), (at(H, zof(x)) * speed(c, zof(x)), one(big(1.0))))), points)
    x0 = complex(0.5L)
    nodes, weights = gauss_rule()
    integral(a, b) = sum(0:3) do k
        m, w = a + (b - a) * (2k + 1) / 8, (b - a) / 8
        sum(w * y * at(g, zof(m + w * x)) * speed(c, zof(m + w * x)) for (x, y) in zip(nodes, weights))
    end
    Pz(x) = at(P // 1, zof(x))
    err = map(points) do x
        want = Pz(x) / Pz(x0) * exp(integral(big(x0), big(x)))
        Float64(abs(big(T(x)) - want) / abs(want)), Float64(abs(big(T(x)) - want)) / error_at(T, x)
    end
    ds = defects(T)
    ok = fixed && missed == 0 && d < 1e-10 && maximum(last, err) <= 1 && h <= 1 && all(x -> x.matches, ds)
    @printf("%-28s %4d charts of τ in %4.1f s; deg P = %2d, %2d zeros in the box off by %.0e, missed %d; H off by %.0e, true/stated %.2f; τ relative %.0e, true/stated %.2f; %d overlaps at most %.2f\n",
        name, length(T), t, Nemo.degree(P), length(found), d, missed, hd, h, maximum(first, err), maximum(last, err), length(ds), maximum(x -> x.defect / x.error, ds))
    flush(stdout)
    return ok
end
function gauss_rule(n=24)
    x = [cospi(big(4i - 1) / (4n + 2)) for i in 1:n]
    w = similar(x)
    for i in 1:n
        dp = zero(x[i])
        for _ in 1:12
            p, q = one(x[i]), zero(x[i])
            for k in 1:n
                p, q = ((2k - 1) * x[i] * p - (k - 1) * q) / k, p
            end
            dp = n * (q - x[i] * p) / (1 - x[i]^2)
            x[i] -= p / dp
        end
        w[i] = 2 / ((1 - x[i]^2) * dp^2)
    end
    return x, w
end

function algebraic(name)
    p = pvi_parametrisation(name)
    S = pvi_algebraic(name)
    T = tau(S)
    v = derivative(p.u) // derivative(p.z)
    ω = exact_density(PVI(p.parameters...), p.u, p.z, v) * derivative(p.z)
    # Residues at the finite points: the poles are simple
    terms = Tuple{Complex{BigFloat}, Complex{BigFloat}}[]
    N, D = numerator(ω), denominator(ω)
    for (f, m) in Nemo.factor(D)
        m == 1 || error("A multiple pole")
        for x in isolate_roots(f)
            push!(terms, (number(x), number(Nemo.evaluate(N, parent(x)(x)) / Nemo.evaluate(Nemo.derivative(D), x))))
        end
    end
    simple = Nemo.degree(N) < Nemo.degree(D)
    # On every sheet: s from u and z, and |τ| as |Π (s - sᵢ)^eᵢ| up to one constant, for real exponents
    R, _ = Nemo.polynomial_ring(Nemo.AcbField(256), "s")
    constants = Float64[]
    for (i, w) in enumerate(S.branches), z in (0.4 + 0.3im, -0.7 + 0.5im, 1.3 - 0.9im, 0.3 - 0.2im, 2.0 + 0.4im)
        roots = number.(Nemo.roots(R(numerator(p.z)) - ball(z) * R(denominator(p.z)); target=200))
        s = argmin(x -> Float64(abs(at(p.u, x) - S(z; branch=i))), roots)
        push!(constants, Float64(real(logtau(T[w], locate(Modular(), z))) - sum(real(e) * log(abs(s - x)) for (x, e) in terms)))
    end
    spread = maximum(constants) - minimum(constants)
    real_exponents = all(t -> abs(imag(t[2])) < 1e-50, terms)
    @printf("P VI, %-16s τ on %d sheets; τ = Π (s - sᵢ)^eᵢ with %d factors, e = %s; log|τ| minus that of the product varies by %.0e over %d points\n", name, length(S), length(terms),
        join(sort!(unique(string(rationalize(Float64(real(e)); tol=1e-12)) for (_, e) in terms)), ", "), spread, length(constants))
    flush(stdout)
    return simple && real_exponents && spread < 1e-10
end

# Mean, variance, skewness and excess kurtosis from F on a grid: the trapezium rule is exact to all digits for so smooth a decay.
function moments(F, a, b, n)
    x = range(a, b; length=n + 1)
    f = [real(F(complex(t)) * hamiltonian_at(F, t)) for t in x]
    h = step(x)
    m(k) = h * sum(t^k * y for (t, y) in zip(x, f))
    μ = m(1) / m(0)
    c(k) = h * sum((t - μ)^k * y for (t, y) in zip(x, f)) / m(0)
    return m(0), μ, c(2), c(3) / c(2)^1.5, c(4) / c(2)^2 - 3
end
hamiltonian_at(F, t) = (c = F[owner(F, t)]; (p, d) = Painleve._tau_pair(c.approximant, (t - center(c)) / c.domain.radius); d / p / c.domain.radius)

function matrix()
    F₂ = atlas(tracy_widom(2; region=Box(-10.0, 8.0, -3.0, 3.0)))
    F₁ = atlas(tracy_widom(1; region=Box(-10.0, 8.0, -0.5, 0.5)))
    ok = true
    points = [-3.0 + 0im, -1.0 + 0im, 0.5 + 0im, -2.0 + 1.5im, -4.0 + 2im, 1.0 - 2.5im]
    d = [(w = airy_fredholm(big(x); n=80).F2; Float64(abs(F₂(x) - w))) for x in points]
    e = maximum(d ./ [error_at(F₂, x) for x in points])
    @printf("F₂: %d charts; against the determinant of the Airy kernel at real and complex points %.0e, true/stated %.2f; %d zeros in the box, the first at %s\n", length(F₂), maximum(d), e, length(zeros(F₂)),
        string(round(argmax(z -> real(z), [z.location for z in zeros(F₂)]); digits=10)))
    ok &= e <= 1
    # Bornemann, Markov Process. Relat. Fields 16 (2010), Table 10
    published = (2 => (-1.7710868074, 0.8131947928, 0.2240842036, 0.0934480876), 1 => (-1.2065335745, 1.6077810345, 0.2934645240, 0.1652429384))
    for (β, want) in published
        F = β == 2 ? F₂ : F₁
        total, got... = moments(F, -9.5, 12.5, 500)
        gap = maximum(abs, got .- want)
        @printf("F%d: mean %.10f, variance %.10f, skewness %.10f, excess kurtosis %.10f; off the published digits by %.0e\n", β, got..., gap)
        ok &= gap < 2e-9 || β == 1 && gap < 2e-9
    end
    k = 0.8
    A = ablowitz_segur(k)
    cover!(A, Box(-6.0, 13.0, -2.0, 2.0))
    D = tau(A, (x, (q, v)) -> v^2 - q^2 * (x + q^2), (Inf,); at=12.0 + 0im)
    d = [(w = airy_fredholm(big(x); kappa=big(k), n=80).F2; Float64(abs(D(x) - w))) for x in (-3.0 + 0im, -1.0 + 1im, -5.0 - 1.5im)]
    @printf("det(1 - k²K), k = %.1f: %.0e from the atlas of the Ablowitz–Segur solution\n", k, maximum(d))
    flush(stdout)
    return ok && maximum(d) < 1e-11
end

function first_equation()
    A = pi_tritronquee()
    cover!(A, Box(-12.0, 12.0, -12.0, 12.0))
    t = @elapsed T = tau(A)
    ps, zs = poles(A), zeros(T)
    d = [minimum(z -> abs(z.location - p.location), zs) for p in ps]
    ds = defects(T)
    @printf("P I, tritronquée, 24 × 24: %d charts of τ in %.1f s; %d zeros for %d poles, off by at most %.0e; log|τ| from %.0f to %.0f; %d overlaps at most %.2f\n", length(T), t, length(zs), length(ps),
        maximum(d), extrema(c -> real(logtau(c, center(c) + 0.1c.domain.radius)), T)..., length(ds), maximum(x -> x.defect / x.error, ds))
    return length(zs) == length(ps) && maximum(d) < 1e-9 && all(x -> x.matches, ds)
end

function main(parts=("rational", "algebraic", "matrix", "first"))
    setprecision(BigFloat, 256) do
        jobs = []
        "rational" in parts && append!(jobs, [
            () -> rational("P II, n = 6", pii_rational(6), rational_pii(6), 6.0),
            () -> rational("P III, n = 3, v = 1/3", piii_rational(3, 1 // 3), rational_piii(3, 1 // 3), 2.0),
            () -> rational("P IV, Hermite (2, 3)", piv_hermite(2, 3), rational_piv_hermite(2, 3), 4.0),
            () -> rational("P IV, Okamoto n = 2", piv_okamoto(2), rational_piv_okamoto(2), 4.0),
            () -> rational("P V, n = 3, s = 1/3", pv_rational(3, 1 // 3), rational_pv(3, 1 // 3), 2.0),
            () -> rational("P VI, n = 3", pvi_rational(3, 1 // 3, 1 // 5), rational_pvi(3, 1 // 3, 1 // 5), 2.0)])
        "algebraic" in parts && append!(jobs, [() -> algebraic(:tetrahedral), () -> algebraic(:klein)])
        "matrix" in parts && push!(jobs, matrix)
        "first" in parts && push!(jobs, first_equation)
        ok = fetch.([Threads.@spawn(f()) for f in jobs])
        all(ok) || error("Parts $(findall(!, ok)) failed.")
    end
end
abspath(PROGRAM_FILE) == @__FILE__() && main((isempty(ARGS) ? () : (ARGS,))...)
