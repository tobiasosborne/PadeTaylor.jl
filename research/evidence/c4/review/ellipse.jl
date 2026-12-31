# Bernstein ellipse targets. Rational curve parameter; crossings numeric at 1000 bits with a zero threshold,
# contacts planted at rational points, arcs sampled at exact rational points. Truth on small data, asked of the package on moved data too.
#
#     scripts/cap julia --project=. -t1 research/evidence/c4/review/ellipse.jl SECONDS SEED
include("arrangement.jl")
using .Orc, PadeTaylor, Random, LinearAlgebra
using .Orc: Q, C, Dsc, E, P, Cir, ind, sg, bf, meet
using PadeTaylor: Root
const B = 1000; const TOL = ldexp(big(1.0), -280)
setprecision(BigFloat, B)
struct Ell
    m::C; h::C; A::Q; b::Q
end
Ell(T) = (ρ = Q(T.ρ); Ell((Orc.cq(T.a) + Orc.cq(T.b)) / 2, (Orc.cq(T.b) - Orc.cq(T.a)) / 2, (ρ + 1 / ρ) / 2, (ρ - 1 / ρ) / 2))
at(e::Ell, s::Q) = e.m + e.h * complex(e.A * (1 - s^2) / (1 + s^2), e.b * 2s / (1 + s^2))
normal(e::Ell, s::Q) = e.h * complex(e.b * (1 - s^2), e.A * 2s)     # outward normal direction at parameter s
inE(p::P, e::Ell) = (x = (p.x - real(e.m)) * real(e.h) + (p.y - imag(e.m)) * imag(e.h); y = (p.y - imag(e.m)) * real(e.h) - (p.x - real(e.m)) * imag(e.h); u = abs2(e.h); sg(x * x * (1 / e.A^2) + y * y * (1 / e.b^2) - u^2) <= 0)
big_(z::C) = complex(bf2(real(z)), bf2(imag(z))); bf2(x::Q) = BigFloat(numerator(x)) / BigFloat(denominator(x))
function crossS(e::Ell, c::Cir)   # real parameters s where the ellipse meets the circle (numeric), s=∞ handled by corners
    mx, my, hx, hy = real(e.m - c.c), imag(e.m - c.c), real(e.h), imag(e.h)
    X = Q[mx + hx * e.A, -2hy * e.b, mx - hx * e.A]; Y = Q[my + hy * e.A, 2hx * e.b, my - hy * e.A]
    pm(a, b) = (
        z = zeros(Q, length(a) + length(b) - 1); for i in eachindex(a),j in eachindex(b)
            z[i + j - 1] += a[i] * b[j]
        end; z
    )
    w = Q[1, 0, 1]; q = pm(X, X) .+ pm(Y, Y) .- c.r2 .* pm(w, w); while !isempty(q)&&iszero(q[end])
        pop!(q)
    end
    n = length(q) - 1; n <= 0&&return BigFloat[]
    a = [bf2(t) / bf2(q[end]) for t in q]; R = 1 + maximum(abs, a[1:n]); z = [R / 2 * cis(big(2.0) * k + 0.3) for k in 1:n]
    f(t) = foldr((c, acc) -> acc * t + c, a)
    for it in 1:4000
        ch = big(0.0); for i in 1:n
            d = f(z[i]); for j in 1:n
                j != i&&(d /= (z[i] - z[j]))
            end; z[i] -= d; ch = max(ch, abs(d) / (1 + abs(z[i])))
        end; ch < ldexp(big(1.0), -900)&&break
    end
    return [real(t) for t in z if abs(imag(t)) < ldexp(1 + abs(t), -300)]
end
rat(x, k) = round(BigInt, ldexp(x, k)) // big(2)^k
function truthE(T, ds)
    e = Ell(T); D = [Dsc(d) for d in ds]; cs = [Cir(d.center, d.radius) for d in ds]; B_ = [(big_(d.c), bf2(d.r2)) for d in D]
    free(p::P) = !any(d -> ind(p, d), D)
    freeN(z) = all(((c, r2),) -> abs2(z - c) - r2 > -TOL, B_)
    for s in (C(1), C(-1))
        free(P(e.m + s * e.A * e.h))&&return false
    end
    ev = [crossS(e, c) for c in cs]
    S = sort!(reduce(vcat, ev; init = BigFloat[]))
    for s in S
        z = big_(e.m) + big_(e.h) * complex(bf2(e.A) * (1 - s^2), bf2(e.b) * 2s) / (1 + s^2); freeN(z)&&return false
    end
    g = vcat(isempty(S) ? BigFloat[0] : BigFloat[S[1] - 1], [(S[k] + S[k + 1]) / 2 for k in 1:(length(S) - 1) if S[k + 1] - S[k] > ldexp(big(1.0), -200)], isempty(S) ? BigFloat[] : BigFloat[S[end] + 1])
    for s in g
        free(P(at(e, rat(s, 260))))&&return false
    end
    for (i, A) in enumerate(cs)
        pts = P[]; for (j, F) in enumerate(cs)
            j == i||append!(pts, meet(A, F))
        end
        for p in pts
            inE(p, e)&&free(p)&&return false
        end
        isempty(pts)&&(p = P(A.c + A.r); inE(p, e)&&free(p)&&return false)
    end
    return true
end
veil(T) = UnionDomain(Domain{Q}[T])
sq(r) = (p = rand(r, [(3, 4, 5), (4, 3, 5), (5, 12, 13), (8, 15, 17), (1, 0, 1), (0, 1, 1)]); complex(Q(p[1] * rand(r, (-1, 1)), p[3]), Q(p[2] * rand(r, (-1, 1)), p[3])))
function cfg(r)
    a = complex(Q(rand(r, -4:4), 2), Q(rand(r, -4:4), 2)); l = Q(rand(r, 1:6), 2); b = a + l * sq(r); T = BernsteinEllipse(a, b, 1 + Q(rand(r, 1:12), rand(r, (4, 8, 3)))); e = Ell(T)
    ds = Disc{Q, Q}[]; ss = [rand(r, (Q(0), Q(1), Q(-1), Q(rand(r, -9:9), rand(r, 1:5)))) for _ in 1:rand(r, 1:2)]
    for _ in 1:rand(r, 1:7)
        s = rand(r, ss); p = rand(r, 1:6) == 1 ? e.m - e.A * e.h : at(e, s); k = rand(r, 1:5); rr = rand(r, (Q(1, 3), Q(1), Q(4), Q(50))); off = rand(r, 1:3) == 1 ? rand(r, (-1, 1)) * Q(2)^-rand(r, (10, 40, 80)) : Q(0)
        if k <= 2 # tangent at p (normal rational only up to length: use squared radius); inside or outside
            n = normal(e, s); t = rand(r, (-1, 1)) * Q(rand(r, 1:20), rand(r, (4, 16))) / (1 + s^2); push!(ds, Disc(p + t * n, Q(1))); c = p + t * n; q = abs2(p - c); x = Orc.rr(Root(q)); ds[end] = x === nothing ? Disc(p + rr * sq(r), rr + off) : Disc(c, x + off)
        elseif k == 3
            push!(ds, Disc(p + rr * sq(r), rr + off))
        elseif k == 4
            push!(ds, Disc(complex(Q(rand(r, -6:6), 2), Q(rand(r, -6:6), 2)), Q(rand(r, 1:8), 2)))
        else
            push!(ds, Disc(e.m, rand(r, (e.A, e.b)) * Orc.rr(Root(abs2(e.h))) + off))
        end
    end
    return T, ds
end
mv(T::Disc, λ, μ, l) = Disc(λ * T.center + μ, l * T.radius); mv(T, λ, μ, l) = BernsteinEllipse(λ * T.a + μ, λ * T.b + μ, T.ρ)
function main(secs, seed0)
    t0 = time(); n = cov = 0; bad = String[]; s = seed0
    while time() - t0 < secs
        s += 1; r = Xoshiro(s); T, ds = cfg(r)
        w = truthE(T, ds); n += 1; cov += w; a = iscovered(veil(T), ds); a == w||push!(bad, "seed $s truth $w pkg $a")
        λ = sq(r) * Q(rand(r, 1:99), rand(r, 1:99)) * Q(10)^rand(r, (0, -20, 20)); l = Orc.rr(Root(abs2(λ))); μ = complex(Q(rand(r, -999:999), rand(r, 1:99)), Q(rand(r, -999:999), rand(r, 1:99))) * l * Q(10)^rand(r, (0, 3, 12))
        b = iscovered(veil(mv(T, λ, μ, l)), [mv(d, λ, μ, l) for d in shuffle(r, ds)]); b == w||push!(bad, "seed $s truth $w moved $b")
        if w && !isempty(ds)
            k = rand(r, eachindex(ds)); es = deleteat!(copy(ds), k); c = Cover(veil(T), es); (truthE(T, es) != !extends(c, ds[k])) && push!(bad, "seed $s extends")
        end
    end
    return println("family 8 ellipse: $n configurations, $cov covered; disagreements: ", isempty(bad) ? "none" : (length(bad), first(bad, 4)))
end
main(parse(Int, ARGS[1]), parse(Int, ARGS[2]))
