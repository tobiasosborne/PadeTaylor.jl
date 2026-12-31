# Independent oracles for the cover test. Nothing here uses the predicates, the
# index or the test points of the package: only the data of discs and domains.
#
# `subdivide` proves "covered" or "not covered" by adaptive subdivision with
# explicit rounding margins. A cell is settled when it lies in one disc or misses
# the target; a cell whose centre is in the target and outside all discs refutes
# the cover. Because covers by open discs of closed targets have room to spare
# (Lean: `exists_margin`), a true cover is always confirmed at some depth. Only an
# uncovered set thinner than the last cells stays open, or a cover whose circles
# nearly touch, because the slack is then a needle too long and thin for cells.
#
# `byangles` decides both ways. It looks at all points that matter on every circle, found
# as angles in high precision: trigonometry and iteration for roots, where the package has
# rational arithmetic. Distances below a tolerance far under the slack of any test case and far
# above the rounding count as zero.

module Oracles

# Runs once: optimizing takes longer than it saves.
Base.Experimental.@compiler_options optimize = 0

using PadeTaylor
using PadeTaylor: Root

# Before Julia 1.11 the precision belongs to the process and not to the task.
const PRECISION = ReentrantLock()
atprecision(f, bits) = VERSION >= v"1.11" ? setprecision(f, BigFloat, bits) :
    lock(() -> setprecision(f, BigFloat, bits), PRECISION)

plain(::Type{F}, z::Complex) where {F} = Complex{F}(F(real(z)), F(imag(z)))
len(::Type{F}, r::Real) where {F} = F(r)
len(::Type{F}, r::Root) where {F} = sqrt(F(r.square))

crossp(u, z) = real(u) * imag(z) - imag(u) * real(z)
dotp(u, z) = real(u) * real(z) + imag(u) * imag(z)

# Functions with Lipschitz constant 1 that are ≤ 0 exactly on the domain.
excess(d::Point, z::Complex{F}) where {F} = abs(z - plain(F, d.z))
excess(d::Segment, z::Complex{F}) where {F} = segdist(plain(F, d.a), plain(F, d.b), z)
excess(d::ClosedDisc, z::Complex{F}) where {F} = abs(z - plain(F, d.center)) - len(F, d.radius)
excess(b::Box, z::Complex{F}) where {F} =
    max(F(b.x0) - real(z), real(z) - F(b.x1), F(b.y0) - imag(z), imag(z) - F(b.y1))
function excess(a::Annulus, z::Complex{F}) where {F}
    ρ = abs(z - plain(F, a.center))
    return max(ρ - len(F, a.outer), len(F, a.inner) - ρ)
end
excess(s::Stadium, z::Complex{F}) where {F} =
    segdist(plain(F, s.a), plain(F, s.b), z) - len(F, s.width)
function excess(e::BernsteinEllipse, z::Complex{F}) where {F}
    a, b, ρ = plain(F, e.a), plain(F, e.b), F(e.ρ)
    return (abs(z - a) + abs(z - b) - abs(b - a) * (ρ + 1 / ρ) / 2) / 2
end
function excess(s::Sector, z::Complex{F}) where {F}
    p = z - plain(F, s.apex)
    u, v = plain(F, s.u), plain(F, s.v)
    ρ = abs(p)
    ring = max(ρ - len(F, s.outer), s.inner === nothing ? -ρ : len(F, s.inner) - ρ)
    hu, hv = -crossp(u, p) / abs(u), -crossp(p, v) / abs(v) # ≤ 0 inside the half planes
    return max(ring, crossp(u, v) < 0 ? min(hu, hv) : max(hu, hv))
end
excess(d::Union{UnionDomain, Polyline}, z) = minimum(p -> excess(p, z), components(d))

function segdist(a, b, z)
    t = clamp(dotp(b - a, z - a) / abs2(b - a), 0, 1)
    return abs(z - (a + t * (b - a)))
end

extent(d::Point) = (d.z, zero(real(d.z)))
extent(d::Union{Segment, Stadium}) = ((d.a + d.b) / 2, abs(Complex{Float64}(d.b - d.a)) / 2 + (d isa Stadium ? len(Float64, d.width) : 0))
extent(d::Union{ClosedDisc, Annulus}) = (d.center, len(Float64, d isa Annulus ? d.outer : d.radius))
extent(d::Sector) = (d.apex, len(Float64, d.outer))
extent(b::Box) = (complex((b.x0 + b.x1) / 2, (b.y0 + b.y1) / 2), Float64(max(b.x1 - b.x0, b.y1 - b.y0)))
extent(e::BernsteinEllipse) = ((e.a + e.b) / 2, abs(Complex{Float64}(e.b - e.a)) * Float64(e.ρ))

# One type for all targets: the loops over parts are compiled once.
parts(@nospecialize(T::Domain)) = convert(Vector{Domain}, components(T))

"""
`:covered`, `:uncovered` or `:open`, for a connected domain. `F` is the working
precision, `depth` the number of halvings, `budget` the number of cells looked at.
"""
function subdivide(@nospecialize(T::Domain), discs, ::Type{F} = Float64; depth = 40, budget = 200_000) where {F}
    all(d -> subdivide1(d, discs, F, depth, budget) === :covered, parts(T)) && return :covered
    any(d -> subdivide1(d, discs, F, depth, budget) === :uncovered, parts(T)) && return :uncovered
    return :open
end

@noinline function subdivide1(@nospecialize(T::Domain), discs, ::Type{F}, depth, budget) where {F}
    c, h = extent(T)
    C, H = plain(F, c), F(h) * F(1.01) + F(1) / 2^10
    cs = [plain(F, d.center) for d in discs]
    rs = [len(F, d.radius) for d in discs]
    size = H + maximum(abs, cs; init = zero(F)) + maximum(rs; init = zero(F)) + abs(C)
    margin = 64 * eps(F) * size
    stack = [(C, H, 0, collect(eachindex(discs)))]
    open, used = false, 0
    while !isempty(stack)
        z, w, k, near = pop!(stack)
        used += 1
        used > budget && return :open
        diag = w * sqrt(F(2)) + margin
        e = excess(T, z)::F
        e > diag && continue
        keep = Int[]
        settled = false
        gap = F(Inf)
        for i in near
            δ = abs(z - cs[i])
            δ + diag < rs[i] && (settled = true; break)
            δ - diag < rs[i] && push!(keep, i)
            gap = min(gap, δ - rs[i])
        end
        settled && continue
        gap > margin && e < -margin && return :uncovered
        if k == depth
            open = true
            continue
        end
        h = w / 2
        for s in (complex(h, h), complex(-h, h), complex(h, -h), complex(-h, -h))
            push!(stack, (z + s, h, k + 1, keep))
        end
    end
    return open ? :open : :covered
end

# Thin targets: the same along the segment, with the parameter in place of cells.
subdivide1(p::Point, discs, ::Type{F}, depth, budget) where {F} =
    subdivide1(p.z, p.z, discs, F, 0)
subdivide1(s::Segment, discs, ::Type{F}, depth, budget) where {F} =
    subdivide1(s.a, s.b, discs, F, depth)
function subdivide1(p::Complex, q::Complex, discs, ::Type{F}, depth::Int) where {F}
    a, b = plain(F, p), plain(F, q)
    cs = [plain(F, d.center) for d in discs]
    rs = [len(F, d.radius) for d in discs]
    margin = 64 * eps(F) * (abs(a) + abs(b) + maximum(abs, cs; init = zero(F)) + maximum(rs; init = zero(F)) + eps(F))
    stack = [(zero(F), one(F), 0)]
    open = false
    while !isempty(stack)
        t0, t1, k = pop!(stack)
        z0, z1 = a + t0 * (b - a), a + t1 * (b - a)
        m = (z0 + z1) / 2
        any(i -> max(abs(z0 - cs[i]), abs(z1 - cs[i])) < rs[i] - margin, eachindex(cs)) && continue
        all(i -> abs(m - cs[i]) > rs[i] + margin, eachindex(cs)) && return :uncovered
        k == depth && (open = true; continue)
        push!(stack, (t0, (t0 + t1) / 2, k + 1), ((t0 + t1) / 2, t1, k + 1))
    end
    return open ? :open : :covered
end

# --- By angles ---------------------------------------------------------------------------

const Big = Complex{BigFloat}
big_(z) = plain(BigFloat, z)

"Angles at which the circle `(c, r)` meets the circle `(a, s)`."
function meetcircle(c, r, a, s, tol)
    d = abs(a - c)
    d < tol && return BigFloat[]
    x = (d^2 + r^2 - s^2) / (2 * d * r)
    abs(x) > 1 + tol && return BigFloat[]
    return angle(a - c) .+ [-1, 1] .* acos(clamp(x, -1, 1))
end
"Angles at which it meets the line through `a` and `b`."
function meetline(c, r, a, b, tol)
    n = im * (b - a) / abs(b - a)
    x = dotp(n, a - c) / r
    abs(x) > 1 + tol && return BigFloat[]
    return angle(n) .+ [-1, 1] .* acos(clamp(x, -1, 1))
end
"""
Angles at which it meets an ellipse. In coordinates where the foci are ±1 the circle is
`t = A + B w`, `|w| = 1`, and the equation of the ellipse a quartic in `w`, since `conj(w) = 1/w`.
"""
function meetellipse(c, r, e, tol)
    m, h, ρ = (big_(e.a) + big_(e.b)) / 2, (big_(e.b) - big_(e.a)) / 2, BigFloat(e.ρ)
    A, B = (c - m) / h, r / h
    p, q = 4 / (ρ + 1 / ρ)^2, 4 / (ρ - 1 / ρ)^2 # x²p + y²q = 1
    # t² (p - q)/4 + conj(t)² (p - q)/4 + |t|² (p + q)/2 = 1, times w².
    u, v = (p - q) / 4, (p + q) / 2
    a = [
        u * conj(B)^2, 2u * conj(A * B) + v * A * conj(B),
        u * A^2 + u * conj(A)^2 + v * (abs2(A) + abs2(B)) - 1,
        2u * A * B + v * conj(A) * B, u * B^2,
    ]
    iszero(a[5]) && return BigFloat[]
    f(w) = (((a[5] * w + a[4]) * w + a[3]) * w + a[2]) * w + a[1]
    z = [Big(0.4 + 0.9im)^k for k in 0:3]
    for _ in 1:2000 # simultaneous iteration; linear at double roots
        change = big(0.0)
        for i in 1:4
            δ = f(z[i]) / (a[5] * prod(z[i] - z[j] for j in 1:4 if j != i))
            z[i] -= δ
            change = max(change, abs(δ))
        end
        change < tol^2 && break
    end
    return [angle(w) for w in z if abs(abs(w) - 1) < sqrt(tol)]
end

angles(c, r, T::ClosedDisc, tol) = meetcircle(c, r, big_(T.center), len(BigFloat, T.radius), tol)
angles(c, r, T::Annulus, tol) =
    reduce(vcat, [meetcircle(c, r, big_(T.center), len(BigFloat, s), tol) for s in (T.inner, T.outer)])
function angles(c, r, b::Box, tol)
    p, q = big_(complex(b.x0, b.y0)), big_(complex(b.x1, b.y1))
    return reduce(vcat, [meetline(c, r, o, o + d, tol) for o in (p, q) for d in (1, im)])
end
function angles(c, r, T::Stadium, tol)
    a, b, w = big_(T.a), big_(T.b), len(BigFloat, T.width)
    n = im * w * (b - a) / abs(b - a)
    return vcat(
        meetcircle(c, r, a, w, tol), meetcircle(c, r, b, w, tol),
        meetline(c, r, a + n, b + n, tol), meetline(c, r, a - n, b - n, tol)
    )
end
function angles(c, r, T::Sector, tol)
    o = big_(T.apex)
    arcs = [meetcircle(c, r, o, len(BigFloat, s), tol) for s in (T.inner, T.outer) if s !== nothing]
    return reduce(vcat, arcs; init = vcat(meetline(c, r, o, o + big_(T.u), tol), meetline(c, r, o, o + big_(T.v), tol)))
end
angles(c, r, T::BernsteinEllipse, tol) = meetellipse(c, r, T, tol)

"Some point of a domain."
somepoint(T::Union{ClosedDisc}) = big_(T.center)
somepoint(T::Annulus) = big_(T.center) + (len(BigFloat, T.inner) + len(BigFloat, T.outer)) / 2
somepoint(T::Box) = big_(complex(T.x0, T.y0))
somepoint(T::Union{Stadium, BernsteinEllipse}) = (big_(T.a) + big_(T.b)) / 2
somepoint(T::Sector) = big_(T.apex) + len(BigFloat, T.outer) * big_(T.u) / abs(big_(T.u))

"""
`:covered` or `:uncovered`, by looking at every circle inside the target at the angles where
something changes and half way between them. All lengths should be of moderate size.
"""
function byangles(@nospecialize(T::Domain), discs; bits = 1024)
    return atprecision(bits) do
        # A crossing at a double root is known to half the digits, about 1e-154. The families have
        # radii off by 1e-40, and near a point of contact that leaves features of size 1e-80.
        tol = big(10.0)^-130
        cs, rs = Big[big_(d.center) for d in discs], BigFloat[len(BigFloat, d.radius) for d in discs]
        held(z) = any(i -> abs(z - cs[i]) < rs[i] - tol, eachindex(cs))
        all(p -> byangles1(p, cs, rs, held, tol), parts(T)) ? :covered : :uncovered
    end
end
byangles1(p::Point, cs, rs, held, tol) = held(big_(p.z))
function byangles1(s::Segment, cs, rs, held, tol)
    a, b = big_(s.a), big_(s.b)
    ts = BigFloat[0, 1]
    for i in eachindex(cs), θ in meetline(cs[i], rs[i], a, b, tol)
        t = dotp(b - a, cs[i] + rs[i] * cis(θ) - a) / abs2(b - a)
        0 <= t <= 1 && push!(ts, t)
    end
    sort!(ts)
    return all(t -> held(a + t * (b - a)), ts) && all(k -> held(a + (ts[k] + ts[k + 1]) / 2 * (b - a)), 1:(length(ts) - 1))
end
@noinline function byangles1(@nospecialize(T::Domain), cs, rs, held, tol)
    held(somepoint(T)) || return false
    for i in eachindex(cs)
        θs = push!(copy(angles(cs[i], rs[i], T, tol)::Vector{BigFloat}), 0)
        for j in eachindex(cs)
            append!(θs, meetcircle(cs[i], rs[i], cs[j], rs[j], tol))
        end
        θs = sort!(mod2pi.(θs))
        push!(θs, θs[1] + 2 * BigFloat(π))
        for k in 1:(length(θs) - 1), θ in (θs[k], (θs[k] + θs[k + 1]) / 2)
            z = cs[i] + rs[i] * cis(θ)
            excess(T, z)::BigFloat <= tol && !held(z) && return false
        end
    end
    return true
end

# --- Witnesses ------------------------------------------------------------------------------

"Coordinates of an exposed point with `bits` bits."
function coordinates(p::ExposedPoint, bits::Int)
    x, y = PadeTaylor.enclose(p.frame, p.lifted, bits)
    return atprecision(() -> complex(BigFloat(PadeTaylor.mid(x)), BigFloat(PadeTaylor.mid(y))), bits)
end

"""
Check a witness numerically at high precision: on the target and outside all
discs, up to `2^(-3bits/8)`. A point where circles touch is a double root, known to half the
digits. For data of moderate size a point that close to a circle is on it.
"""
function truly_uncovered(@nospecialize(T::Domain), discs, p::ExposedPoint; bits = 512)
    z = coordinates(p, bits)
    return atprecision(bits) do
        tol = big(2.0)^(-3bits ÷ 8)
        excess(T, z) <= tol && all(d -> abs(z - plain(BigFloat, d.center)) >= len(BigFloat, d.radius) - tol, discs)
    end
end

"""
    boundary(domain, n)

Points of the boundary of a domain, `n` to each smooth piece, computed from angles in Float64:
for the distances, the bounding box and the depth.
"""
boundary(d::ClosedDisc, n) = arc(d.center, len(Float64, d.radius), 0, 2π, n)
arc(c, r, α, β, n) = [Complex{Float64}(c) + r * cis(α + (β - α) * k / n) for k in 0:n]
line(a, b, n) = [Complex{Float64}(a) + (Complex{Float64}(b) - Complex{Float64}(a)) * k / n for k in 0:n]
boundary(d::Segment, n) = line(d.a, d.b, n)
function boundary(b::Box, n)
    c = (complex(b.x0, b.y0), complex(b.x1, b.y0), complex(b.x1, b.y1), complex(b.x0, b.y1))
    return reduce(vcat, [line(c[k], c[mod1(k + 1, 4)], n) for k in 1:4])
end
boundary(d::Annulus, n) =
    vcat(arc(d.center, len(Float64, d.inner), 0, 2π, n), arc(d.center, len(Float64, d.outer), 0, 2π, n))
function boundary(s::Stadium, n)
    a, b, w = Complex{Float64}(s.a), Complex{Float64}(s.b), len(Float64, s.width)
    φ = angle(b - a)
    m = w * cis(φ + π / 2)
    return vcat(line(a + m, b + m, n), line(a - m, b - m, n), arc(b, w, φ - π / 2, φ + π / 2, n), arc(a, w, φ + π / 2, φ + 3π / 2, n))
end
function boundary(s::Sector, n)
    r, R = s.inner === nothing ? 0.0 : len(Float64, s.inner), len(Float64, s.outer)
    α = angle(Complex{Float64}(s.u))
    β = α + mod(angle(Complex{Float64}(s.v)) - α, 2π)
    c = Complex{Float64}(s.apex)
    return vcat(arc(c, r, α, β, n), arc(c, R, α, β, n), line(c + r * cis(α), c + R * cis(α), n), line(c + r * cis(β), c + R * cis(β), n))
end
function boundary(e::BernsteinEllipse, n)
    a, b, ρ = Complex{Float64}(e.a), Complex{Float64}(e.b), Float64(e.ρ)
    return [(a + b) / 2 + (b - a) / 4 * (ρ * cis(2π * k / n) + cis(-2π * k / n) / ρ) for k in 0:n]
end

end # module
