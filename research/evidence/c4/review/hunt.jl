# Random degenerate configurations, asked of the package and of `arrangement.jl`.
#
#     scripts/cap julia --project=. -t1 research/evidence/c4/review/hunt.jl FAMILY SECONDS SEED
#
# Families 1 to 7: small lattice; circles through special points of the target, tangent and
# transversal; chains of tangent discs; critical lattices; coincident, huge and tiny discs; three nearly
# tangent discs around a hole; discs that touch the axes. Each is asked in Rational{BigInt}, half of
# them after z ↦ λz + μ, most also in Float64, some in BigFloat and with the kernel `Exact`; an eighth is
# grown disc by disc, with `extends` against the oracle at each step.
include("arrangement.jl")
using .Orc, PadeTaylor, Random
using PadeTaylor: Root
const Q = Rational{BigInt}; const C = Complex{Q}
const pyt = [(3, 4, 5), (4, 3, 5), (5, 12, 13), (12, 5, 13), (8, 15, 17), (15, 8, 17), (1, 0, 1), (0, 1, 1), (7, 24, 25), (20, 21, 29)]
unit(r) = (p = rand(r, pyt); complex(Q(p[1] * rand(r, (-1, 1)), p[3]), Q(p[2] * rand(r, (-1, 1)), p[3])))
zz(r, n) = complex(Q(rand(r, -n:n)), Q(rand(r, -n:n)))
hz(r, n) = zz(r, 2n) / 2
eps_(r) = rand(r, 1:3) == 1 ? rand(r, (-1, 1)) * Q(2)^-rand(r, (10, 30, 45, 60, 90, 200)) : Q(0)
rad(r) = Q(rand(r, 1:8), 2)
function target(r, k)
    a = hz(r, 2)
    k == 1 && return Box(real(a), real(a) + rand(r, 1:4) // Q(2), imag(a), imag(a) + rand(r, 1:4) // Q(2))
    k == 2 && return ClosedDisc(a, rad(r))
    k == 3 && return Segment(a, a + unit(r) * rad(r))
    k == 4 && return Stadium(a, a + unit(r) * rad(r), rad(r) / 2)
    k == 5 && (s = rad(r); return Annulus(a, s, s + rad(r)))
    if k == 6||k == 7
        u, v = k == 6 ? (unit(r), unit(r)) : (zz(r, 2), zz(r, 2))
        while iszero(u)||iszero(v)||(imag(conj(u) * v) == 0&&real(conj(u) * v) > 0)
            u, v = unit(r), zz(r, 2)
        end
        s = rand(r, Bool) ? Q(0) : rad(r); return Sector(a, s, s + rad(r), u, v)
    end
    k == 8 && return Point(a)
    k == 9 && return Polyline([hz(r, 2) for _ in 1:rand(r, 1:4)])
    return k == 10 && return UnionDomain(Domain{Q}[target(r, rand(r, 1:8)) for _ in 1:rand(r, 2:3)])
end
# special points of a target, with an outward normal
function spots(r, T)
    T isa UnionDomain && return spots(r, rand(r, T.parts))
    T isa Polyline && (z = rand(r, T.vertices); return z, unit(r))
    T isa Point && return T.z, unit(r)
    T isa Box && return (complex(rand(r, (T.x0, T.x1, (T.x0 + T.x1) / 2)), rand(r, (T.y0, T.y1))), rand(r, (unit(r), C(im), C(-im))))
    T isa ClosedDisc && (n = unit(r); return T.center + T.radius * n, n)
    T isa Annulus && (n = unit(r); return T.center + rand(r, (T.inner, T.outer)) * n, n)
    if T isa Segment||T isa Stadium
        u = T.b - T.a; n = u / Orc.rr(Root(abs2(u))); m = n * C(im)
        T isa Segment && return rand(r, (T.a, T.b, (T.a + T.b) / 2)), rand(r, (m, -m, n, -n, unit(r)))
        return rand(r, ((T.b + T.width * n, n), (T.a + T.width * m, m), (T.b - T.width * m, -m), ((T.a + T.b) / 2 + T.width * m, m)))
    end
    s = T; n = unit(r); l = Orc.rr(Root(abs2(s.u))); w = l === nothing ? n : s.u / l
    return rand(r, ((s.apex, n), (s.apex + s.outer * w, w), (s.apex + s.outer * n, n), (s.apex + (s.inner === nothing ? s.outer / 2 : s.inner) * n, -n)))
end
# families: discs
function family(r, f)
    T = target(r, rand(r, 1:10)); n = rand(r, 1:9)
    if f == 1 # small lattice
        ds = [Disc(hz(r, 3), rad(r)) for _ in 1:n]
    elseif f == 2 # all circles through one or two special points of the target, tangent and transversal
        ds = Disc{Q, Q}[]; ps = [spots(r, T) for _ in 1:rand(r, 1:2)]
        for _ in 1:n
            (p, m) = rand(r, ps); w = rand(r, (m, -m, m * C(im), -m * C(im), unit(r), unit(r), unit(r))); s = rand(r, (Q(1, 3), Q(1), Q(3), Q(20), Q(1000))); push!(ds, Disc(p + s * w, s + eps_(r) * s))
        end
    elseif f == 3 # chains of tangent discs, external and internal, along a direction, with fillers
        p, m = spots(r, T); w = unit(r); s = rad(r) / 2; ds = [Disc(p, s)]; z = p
        for _ in 1:n
            s2 = rand(r, (s, s / 2, 2s)); z = z + rand(r, (1, 1, 1, -1)) * (s + s2) * w; push!(ds, Disc(z, s2 + eps_(r))); s = s2; rand(r, 1:4) == 1&&push!(ds, Disc(z + w * s / 2, s / 2))
        end
        append!(ds, [Disc(p + s * unit(r), s * rand(r, 1:3) + eps_(r)) for _ in 1:rand(r, 0:4)])
    elseif f == 4 # square lattice of critical pythagorean kind: spacing 6×8, radius 5 -> isolated centres; scaled to target
        h = Q(1, rand(r, 2:4)); o = rand(r, (C(0), hz(r, 1) * h)); ρ = 5h / 4 + eps_(r) * h; T = rand(r, (T, Box(Q(0), Q(3h), Q(0), Q(2h)), ClosedDisc(o + complex(3h / 4, h), h)))
        ds = [Disc(o + complex(6h / 4 * i, 8h / 4 * j), ρ) for i in -3:3 for j in -2:3]; for _ in 1:rand(r, 0:2)
            deleteat!(ds, rand(r, eachindex(ds)))
        end
    elseif f == 5 # coincident, concentric, huge, tiny, nearly collinear; disc equal to target
        z = T isa ClosedDisc ? T.center : hz(r, 2); ds = Disc{Q, Q}[]
        for _ in 1:n
            k = rand(r, 1:6); e = Q(2)^rand(r, (500, 60, -60, -500)); w = unit(r); p, m = spots(r, T)
            push!(ds, k == 1 ? Disc(z, rad(r)) : k == 2&&T isa ClosedDisc ? Disc(T.center, T.radius + eps_(r)) : k == 3 ? Disc(p + Q(2)^500 * w, Q(2)^500 + eps_(r)) : k == 4 ? Disc(p, Q(2)^-500) : k == 5 ? Disc(p + Q(2)^-500 * w, rad(r)) : isempty(ds) ? Disc(z, rad(r)) : rand(r, ds))
        end
    elseif f == 6 # three nearly tangent discs, holes with cusps, target around the hole
        δ = Q(2)^-rand(r, 20:60) * rand(r, (0, 1, 1, 1, -1)); c = [C(0), C(3), C(4im)]; t = [C(1), C(im), complex(Q(9 // 5), Q(8 // 5))]; o = [C(-im), C(-1), complex(Q(4 // 5), Q(3 // 5))]
        ds = [Disc(c[i], i + δ) for i in 1:3]; for i in 1:3
            rand(r, 1:6) == 1||push!(ds, Disc(t[i] + o[i] / 2, Q(1 // 2) + Q(2)^-rand(r, 20:50)))
        end
        T = rand(r, (ClosedDisc(complex(Q(1), Q(1)), Q(1)), ClosedDisc(complex(Q(1), Q(1)), 1 + Q(2)^-40))); rand(r, 1:3) == 1&&push!(ds, Disc(complex(Q(1), Q(1)), rand(r, (Q(1, 2), Q(1), Q(3, 4)))))
    end
    if f == 7
        T = target(r, rand(r, (1, 2, 3, 8, 10))); dy(k) = Q(rand(r, -24:24), 2^k); ds = Disc{Q, Q}[]
        rand(r, Bool)&&push!(ds, Disc(complex(Q(1000), Q(1000)), Q(100)))
        for _ in 1:rand(r, 3:10)
            s = Q(rand(r, 1:12), rand(r, (2, 4, 8))); k = rand(r, 1:4); z = k == 1 ? complex(rand(r, (-1, 1)) * s, dy(3)) : k == 2 ? complex(dy(3), rand(r, (-1, 1)) * s) : k == 3 ? s * complex(Q(rand(r, (-1, 1))), Q(rand(r, (-1, 1)))) : complex(dy(3), dy(3)); push!(ds, Disc(z, s))
        end
    end
    # nearly covering: close the holes by enlarging
    if rand(r, 1:3) == 1 && f != 4 && f < 6
        p, _ = spots(r, T); push!(ds, Disc(p, rand(r, (Q(2), Q(4), Q(1, 4))))) ; push!(ds, Disc(hz(r, 2), Q(3)))
    end
    return T, ds
end
im_(T::Box, λ, μ) = Box(λ * complex(T.x0, T.y0) + μ, λ * complex(T.x1, T.y1) + μ)
function im_(T, λ, μ)
    a = abs2(λ); l = Orc.rr(Root(a)); g(z) = λ * z + μ
    return T isa ClosedDisc ? ClosedDisc(g(T.center), l * T.radius) : T isa Disc ? Disc(g(T.center), l * T.radius) : T isa Point ? Point(g(T.z)) : T isa Segment ? Segment(g(T.a), g(T.b)) :
        T isa Stadium ? Stadium(g(T.a), g(T.b), l * T.width) : T isa Annulus ? Annulus(g(T.center), l * T.inner, l * T.outer) : T isa Sector ? Sector(g(T.apex), T.inner === nothing ? Q(0) : l * T.inner, l * T.outer, λ * T.u, λ * T.v) :
        T isa Polyline ? Polyline(g.(T.vertices)) : UnionDomain(Domain{Q}[im_(p, λ, μ) for p in T.parts])
end
hasbox(T) = T isa Box||T isa UnionDomain&&any(hasbox, T.parts)
veil(T) = UnionDomain(Domain{PadeTaylor.numbertype(T)}[T])
conv(::Type{F}, T) where {F} = (
    g(z::Complex) = complex(F(real(z)), F(imag(z))); g(x::Real) = F(x);
    T isa Disc ? Disc(g(T.center), g(T.radius)) : T isa ClosedDisc ? ClosedDisc(g(T.center), g(T.radius)) : T isa Point ? Point(g(T.z)) : T isa Segment ? Segment(g(T.a), g(T.b)) : T isa Box ? Box(g(T.x0), g(T.x1), g(T.y0), g(T.y1)) :
        T isa Stadium ? Stadium(g(T.a), g(T.b), g(T.width)) : T isa Annulus ? Annulus(g(T.center), g(T.inner), g(T.outer)) : T isa Sector ? Sector(g(T.apex), T.inner === nothing ? F(0) : g(T.inner), g(T.outer), g(T.u), g(T.v)) :
        T isa Polyline ? Polyline(g.(T.vertices)) : UnionDomain(Domain{F}[conv(F, p) for p in T.parts])
)
function same(x, y)
    return x === y||(typeof(x) == typeof(y)&&all(f -> same(getfield(x, f), getfield(y, f)), fieldnames(typeof(x))))
end
backQ(d) = conv(Q, d)
# a claimed gain, checked in the reviewer's arithmetic (or, for nested surds, with 2000 bits)
function certified(p::ExposedPoint, T, ds, d)
    l = p.lifted; o = p.frame.origin
    if l.x isa PadeTaylor.Surd{Q}
        s(a, c) = (iszero(l.w.b)||error("w"); Orc.E(a.a / l.w.a + c, a.b / l.w.a, a.d)); z = Orc.P(s(l.x, real(o)), s(l.y, imag(o)))
    elseif l.x isa Q
        z = Orc.P(complex(l.x / l.w, l.y / l.w) + o)
    else
        return p in d && p in T && !any(e -> p in e, ds)
    end
    return Orc.ind(z, Orc.Dsc(d)) && any(t -> Orc.inT(z, t), components(T)) && !any(e -> Orc.ind(z, Orc.Dsc(e)), ds)
end
function onecase(seed, f)
    r = Xoshiro(seed); T, ds = family(r, f); tag = String[]
    if rand(r, 1:2) == 1
        λ = C(Q(rand(r, 1:99), rand(r, 1:99)) * Q(10)^rand(r, (0, 0, -30, 30))); hasbox(T)||(λ *= unit(r))
        μ = complex(Q(rand(r, -999:999), rand(r, 1:99)), Q(rand(r, -999:999), rand(r, 1:99))) * Orc.rr(Root(abs2(λ))) * Q(10)^rand(r, (0, 2, 4, 8, 20))
        T = im_(T, λ, μ); ds = [im_(d, λ, μ) for d in ds]
    end
    o = Orc.uncovered(T, ds, seed % 4 == 1); truth = o === nothing; V = veil(T)
    a = iscovered(V, ds); a == truth||push!(tag, "rational says $a")
    seed % 4 == 0 && (b = iscovered(V, ds; kernel = Exact()); b == truth||push!(tag, "Exact kernel says $b"))
    # incremental, adversarial order with duplicates; extends against brute force
    if seed % 8 == 0
        es = shuffle(r, vcat(ds, rand(r, ds, rand(r, 0:2)))); cv = Cover(V, Disc{Q, Q}[])
        for (k, e) in enumerate(es)
            k <= 7 && (x = extends(cv, e); y = Orc.newly(T, es[1:(k - 1)], e) !== nothing; x == y||(x&&certified(gain(cv, e), T, es[1:(k - 1)], e))||push!(tag, "extends says $x after $(k - 1)"))
            push!(cv, e); k <= 5 && (iscovered(cv) == (Orc.uncovered(T, es[1:k], false) === nothing)||push!(tag, "prefix $k wrong"))
        end
        iscovered(cv) == truth||push!(tag, "incremental order")
        !truth && (
            for _ in 1:3
                p, _ = spots(r, T); d = Disc(p + rand(r, (C(0), unit(r) / 8, unit(r) / 2)), rand(r, (Q(1, 8), Q(1, 2), Q(2)^-50))); x = extends(cv, d); y = Orc.newly(T, es, d) !== nothing; x == y||(x&&certified(gain(cv, d), T, es, d))||push!(tag, "extends candidate says $x")
            end
        )
    end
    # the same configuration, in Float64 where exactly representable, else rounded and judged anew
    TF, dF = try
        conv(Float64, T), [conv(Float64, d) for d in ds]
    catch
        nothing, nothing
    end
    fl = 0
    if TF !== nothing && !(TF isa Stadium) && !(TF isa UnionDomain && any(p -> p isa Stadium, TF.parts))
        TB, dB = conv(Q, TF), [conv(Q, d) for d in dF]; tf = Orc.uncovered(TB, dB, false) === nothing; fl = 1
        x = try
            iscovered(veil(TF), dF)
        catch e
            e isa InvalidDomain ? tf : rethrow()
        end
        x == tf||push!(tag, "Float64 says $x")
        if seed % 3 == 0
            Tb, db = conv(BigFloat, TF), [conv(BigFloat, d) for d in dF]; x = iscovered(veil(Tb), db); x == tf||push!(tag, "BigFloat says $x")
        end
    end
    return truth, tag, fl
end
f0, secs, start = parse.(Int, ARGS)
names = ["lattice", "through special points", "tangent chains", "critical lattice", "coincident/huge/tiny", "cusp holes", "tangent to the axes"]
t0 = time(); lk = ReentrantLock(); N = Threads.Atomic{Int}(start)
n = 0;cov = 0;nf = 0;bad = Dict{String, Int}();shown = Dict{String, Int}()
Threads.@threads for _ in 1:Threads.nthreads()
    while time() - t0 < secs
        s = Threads.atomic_add!(N, 1)
        c, tag, fl = try
            onecase(s, f0)
        catch e
            (false, ["ERROR " * first(sprint(showerror, e), 160)], 0)
        end
        lock(lk) do;
            global n += 1; global cov += c; global nf += fl
            for t in tag
                k = replace(t, r"\d+" => "#"); startswith(t, "ERROR")||(k = t); bad[k] = get(bad, k, 0) + 1; if !haskey(shown, k)
                    shown[k] = s
                end
            end
        end
    end
end
println("family $f0 $(names[f0]): $n configurations, $cov covered, $nf also as Float64; disagreements: ", isempty(bad) ? "none" : [(k, v, "seed $(shown[k])") for (k, v) in bad])
