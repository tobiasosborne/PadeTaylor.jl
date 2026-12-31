# The reviewer's exact oracle for `iscovered` and `extends`: shares no code with the package but the
# types of the data. The circles of the discs and the curves that bound the target cut the
# plane into vertices, arcs and faces. If an open cover misses a point of a closed target, it misses a
# vertex or a point of an arc. Every vertex is tested in Q(√D), and every arc at a rational
# point of the curve; membership is by the definitions of the sets.
module Orc
using PadeTaylor
using PadeTaylor: Root
const Q = Rational{BigInt}; const C = Complex{Q}
struct E
    a::Q; b::Q; D::Q
end            # a + b√D
E(a::Q, D::Q) = E(a, Q(0), D)
Base.:+(x::E, y::E) = E(x.a + y.a, x.b + y.b, x.D); Base.:-(x::E, y::E) = E(x.a - y.a, x.b - y.b, x.D)
Base.:*(x::E, y::E) = E(x.a * y.a + x.b * y.b * x.D, x.a * y.b + x.b * y.a, x.D)
Base.:-(x::E, q::Q) = E(x.a - q, x.b, x.D); Base.:*(x::E, q::Q) = E(x.a * q, x.b * q, x.D)
function sg(x::E)
    (iszero(x.b)||iszero(x.D)) && return Int(sign(x.a))
    s = x.a^2 - x.b^2 * x.D
    x.a >= 0 && x.b > 0 && return 1
    x.a <= 0 && x.b < 0 && return -1
    return x.a > 0 ? Int(sign(s)) : -Int(sign(s))
end
struct P
    x::E; y::E
end
P(z::C) = P(E(real(z), Q(0)), E(imag(z), Q(0)))
d2(p::P, c::C) = (u = p.x - real(c); v = p.y - imag(c); u * u + v * v)
dotp(p::P, a::C, u::C) = (p.x - real(a)) * real(u) + (p.y - imag(a)) * imag(u)
crs(u::C, p::P, a::C) = (p.y - imag(a)) * real(u) - (p.x - real(a)) * imag(u)
sq(r::Real) = Q(r)^2; sq(r::Root) = Q(r.square)
cq(z) = complex(Q(real(z)), Q(imag(z)))
struct Dsc
    c::C; r2::Q
end
Dsc(d::Disc) = Dsc(cq(d.center), sq(d.radius))
ind(p::P, d::Dsc) = sg(d2(p, d.c) - d.r2) < 0
# closed membership, from the definitions
inT(p::P, T::ClosedDisc) = sg(d2(p, cq(T.center)) - sq(T.radius)) <= 0
inT(p::P, T::Annulus) = (d = d2(p, cq(T.center)); sg(d - sq(T.outer)) <= 0 && sg(d - sq(T.inner)) >= 0)
inT(p::P, T::Point) = iszero(sg(p.x - Q(real(T.z)))) && iszero(sg(p.y - Q(imag(T.z))))
inT(p::P, T::Box) = sg(p.x - Q(T.x0)) >= 0&&sg(p.x - Q(T.x1)) <= 0&&sg(p.y - Q(T.y0)) >= 0&&sg(p.y - Q(T.y1)) <= 0
inT(p::P, T::Segment) = (a = cq(T.a); b = cq(T.b); u = b - a; sg(crs(u, p, a)) == 0 && sg(dotp(p, a, u)) >= 0 && sg(dotp(p, b, u)) <= 0)
function inT(p::P, T::Stadium)
    a = cq(T.a);b = cq(T.b);u = b - a;w = sq(T.width)
    return sg(d2(p, a) - w) <= 0 || sg(d2(p, b) - w) <= 0 || (sg(dotp(p, a, u)) >= 0 && sg(dotp(p, b, u)) <= 0 && (c = crs(u, p, a); sg(c * c - w * abs2(u)) <= 0))
end
function inT(p::P, T::Sector)
    a = cq(T.apex);u = cq(T.u);v = cq(T.v); d = d2(p, a)
    sg(d - sq(T.outer)) <= 0 || return false
    T.inner === nothing || sg(d - sq(T.inner)) >= 0 || return false
    sg(d) == 0 && return true
    # ccw from u to v: classify angles relative to u by half plane
    cu = sg(crs(u, p, a)); du = sg(dotp(p, a, u)); cv = sign(real(u) * imag(v) - imag(u) * real(v))
    left_v = sg(crs(v, p, a))   # >0: p is ccw of v within half a turn
    cu == 0 && du > 0 && return true
    if cv > 0
        return cu > 0 && left_v <= 0
    elseif cv < 0
        return cu > 0 || (cu == 0) || left_v <= 0
    else
        return cu >= 0
    end                   # opening is exactly half a turn
end
# curves
struct Cir
    c::C; r2::Q; r::Union{Nothing, Q}
end
struct Lin
    p::C; u::C
end
rr(r::Real) = Q(r); function rr(r::Root)
    n, d = numerator(r.square), denominator(r.square); s, t = isqrt(BigInt(n)), isqrt(BigInt(d))
    return s^2 == n&&t^2 == d ? s // t : nothing
end
Cir(c, r) = Cir(cq(c), sq(r), rr(r))
curves(T::ClosedDisc) = Any[Cir(T.center, T.radius)]
curves(T::Annulus) = Any[Cir(T.center, T.inner), Cir(T.center, T.outer)]
curves(T::Point) = Any[]
curves(T::Segment) = Any[Lin(cq(T.a), cq(T.b) - cq(T.a))]
function curves(T::Box)
    a = complex(Q(T.x0), Q(T.y0));b = complex(Q(T.x1), Q(T.y1)); e = C(1);i = C(im)
    return Any[Lin(a, e), Lin(a, i), Lin(b, e), Lin(b, i)]
end
function curves(T::Sector)
    o = Any[Lin(cq(T.apex), cq(T.u)), Lin(cq(T.apex), cq(T.v)), Cir(T.apex, T.outer)]; T.inner === nothing || push!(o, Cir(T.apex, T.inner))
    return o
end
function curves(T::Stadium)     # needs rational |b-a| and width
    a = cq(T.a);b = cq(T.b);u = b - a; l = rr(Root(abs2(u))); w = rr(T.width); (l === nothing||w === nothing) && error("irrational stadium")
    n = u * C(im) * (w / l)
    return Any[Lin(a + n, u), Lin(a - n, u), Cir(T.a, T.width), Cir(T.b, T.width)]
end
marks(T::Point) = [P(cq(T.z))]; marks(T::Segment) = [P(cq(T.a)), P(cq(T.b))]
marks(T::Stadium) = (a = cq(T.a); b = cq(T.b); u = b - a; n = u * C(im) * (rr(T.width) / rr(Root(abs2(u)))); [P(a + n), P(a - n), P(b + n), P(b - n)])
marks(T::Sector) = [P(cq(T.apex))]; marks(T) = P[]
function meet(A::Cir, B::Cir)
    d = B.c - A.c; D = abs2(d); iszero(D)&&return P[]; N = D + A.r2 - B.r2; Δ = 4D * A.r2 - N^2; Δ < 0&&return P[]
    return [P(E(real(A.c) + N * real(d) / 2D, -s * imag(d) / 2D, Δ), E(imag(A.c) + N * imag(d) / 2D, s * real(d) / 2D, Δ)) for s in (Δ == 0 ? (Q(0),) : (Q(1), Q(-1)))]
end
function meet(A::Cir, L::Lin)
    w = L.p - A.c;U = abs2(L.u);t = -(real(w) * real(L.u) + imag(w) * imag(L.u)) / U; f = w + t * L.u; h = (A.r2 - abs2(f)) / U; h < 0&&return P[]
    return [P(E(real(A.c) + real(f), s * real(L.u), h), E(imag(A.c) + imag(f), s * imag(L.u), h)) for s in (h == 0 ? (Q(0),) : (Q(1), Q(-1)))]
end
meet(L::Lin, A::Cir) = meet(A, L)
function meet(L::Lin, M::Lin)
    c = real(L.u) * imag(M.u) - imag(L.u) * real(M.u); iszero(c)&&return P[]; w = M.p - L.p; t = (real(w) * imag(M.u) - imag(w) * real(M.u)) / c
    return [P(L.p + t * L.u)]
end
const BITS = 320
bf(x::Q) = BigFloat(numerator(x); precision = BITS) / BigFloat(denominator(x); precision = BITS)
bf(e::E) = iszero(e.b) ? bf(e.a) : bf(e.a) + bf(e.b) * sqrt(bf(e.D))
param(A::Cir, p::P) = atan(bf(p.y - imag(A.c)), bf(p.x - real(A.c)))
param(L::Lin, p::P) = abs(real(L.u)) >= abs(imag(L.u)) ? bf(p.x - real(L.p)) / bf(real(L.u)) : bf(p.y - imag(L.p)) / bf(imag(L.u))
tobig(x::BigFloat, gap) = (k = max(8, 8 - exponent(gap)); round(BigInt, ldexp(x, k)) // big(2)^k)
"Representatives of the 0-cells and of the bounded 1-cells of the curves `mine` in the arrangement with `all`."
function cells(mine, all, full = true)
    out = P[]
    for A in mine
        ev = P[]; for B in all
            B === A||append!(ev, meet(A, B))
        end
        append!(out, ev)
        if A isa Cir && A.r === nothing
            isempty(ev) && push!(out, P(E(real(A.c), Q(1), A.r2), E(imag(A.c), A.r2))); continue
        end
        full || isempty(ev) || continue
        ts = sort!([param(A, p) for p in ev])
        if A isa Cir
            if isempty(ts)
                push!(out, P(A.c + A.r)); continue
            end
            push!(ts, ts[1] + 2 * BigFloat(pi; precision = BITS))
        end
        for k in 1:(length(ts) - 1)
            g = ts[k + 1] - ts[k]; g < ldexp(big(1.0), -200)&&continue
            m = (ts[k] + ts[k + 1]) / 2
            if A isa Lin
                push!(out, P(A.p + tobig(m, g) * A.u))
            else
                m = rem2pi(m, RoundNearest); q = 0
                if abs(m) > 2
                    m = rem2pi(m - BigFloat(pi; precision = BITS), RoundNearest); q = 2
                end
                t = tobig(tan(m / 2), g); z = complex(1 - t^2, 2t) / (1 + t^2); q == 2&&(z = -z); push!(out, P(A.c + A.r * z))
            end
        end
    end
    return out
end
parts(T) = components(T)
function uncovered(T, ds, full = true)      # a point of T in no disc, or nothing (T connected or not)
    D = [Dsc(d) for d in ds]; cd = Any[Cir(d.center, d.radius) for d in ds]
    for t in parts(T)
        ct = curves(t); al = vcat(ct, cd)
        for p in Iterators.flatten((marks(t), cells(al, al, full)))
            inT(p, t) && !any(d -> ind(p, d), D) && return p
        end
    end
    return nothing
end
function newly(T, ds, d)        # a point of T ∩ d in no disc of ds
    D = [Dsc(e) for e in ds]; cd = Any[Cir(e.center, e.radius) for e in ds]; cand = Dsc(d); cc = Cir(d.center, d.radius)
    for t in parts(T)
        ct = curves(t); al = vcat(ct, cd)
        for p in Iterators.flatten((marks(t), (P(cand.c),), cells(al, push!(copy(al), cc))))
            ind(p, cand) && inT(p, t) && !any(e -> ind(p, e), D) && return p
        end
    end
    return nothing
end
end
