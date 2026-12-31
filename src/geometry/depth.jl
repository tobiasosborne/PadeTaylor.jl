# Depth, distances and exact relations between discs and domains.

"""
    center(domain)

The point where [`depth`](@ref) is zero: the middle of a disc, a box, a stadium or
an ellipse. For sectors and annuli, the point half way between the radii on the
middle of the opening (on the positive real direction for an annulus), rounded.

```jldoctest
julia> using PadeTaylor

julia> center(Box(0, 2, 0, 4))
1.0 + 2.0im
```
"""
center(d::Union{Disc, ClosedDisc}) = d.center
center(b::Box) = complex((b.x0 + b.x1) / 2, (b.y0 + b.y1) / 2)
center(s::Union{Stadium, BernsteinEllipse}) = (s.a + s.b) / 2
center(a::Annulus) = a.center + (float(a.inner) + float(a.outer)) / 2
function center(s::Sector)
    u, v = unit(s.u), unit(s.v)
    # The bisector, computed without cancellation for any opening.
    w = real(conj(u) * v) >= 0 ? (s.reflex ? -(u + v) : u + v) : (v - u) * complex(0, -1)
    return s.apex + (radiusof(s.inner) + float(s.outer)) / 2 * unit(w)
end
unit(z::Complex) = (w = float(z); m = max(abs(real(w)), abs(imag(w))); w /= m; w / abs(w))
radiusof(r) = float(r)
radiusof(::Nothing) = false

nointerior(d) = throw(
    InvalidDomain("$d has no interior, so no depth. Use neighbourhood(domain, w).")
)
center(d::Union{Point, Segment, Polyline}) = nointerior(d)

"""
    depth(disc, z)
    depth(domain, z)

How deep `z` sits: 0 at the [`center`](@ref), positive elsewhere except in annuli, 1 exactly on the boundary, less
than 1 inside, more outside, continuous, and unchanged when the domain and `z`
are moved, turned and scaled together.

* Discs, boxes, stadiums and ellipses: the Minkowski gauge about the centre, the
  factor by which the domain must be scaled to have `z` on its boundary. For a
  disc this is `|z - c| / r`. Lean: `depth_convex_eq_one_iff`,
  `depth_convex_lt_one_iff`, `depth_convex_continuous`, `depth_convex_similarity`,
  `gauge_closedBall_eq`, `gauge_boxSet`, `gauge_ellipse_le_iff`.
* Annuli: the distance from the middle circle over half the width. It is zero on
  that whole circle. Lean: `annulusDepth_eq_one_iff`, `annulusDepth_lt_one_iff`,
  `annulusDepth_similarity`.
* Sectors: with `p` the centre and `B` the boundary,
  `|z - p| / (|z - p| + dist(z, B))` inside and `1 + dist(z, B) / dist(p, B)`
  outside. Lean: `distGauge_eq_one_iff`, `distGauge_lt_one_iff`,
  `distGauge_continuous`, `distGauge_similarity`.
* Unions: the least depth of the parts. It is still continuous, at most 1 exactly
  on the union, but may be 1 where parts touch in the interior.

Values are rounded for irrational results; membership is decided exactly by `in`,
not by comparing a rounded depth with 1.

```jldoctest
julia> using PadeTaylor

julia> depth(Disc(1, 2), 2), depth(Box(-1, 1, -2, 2), 1im), depth(Stadium(0, 2, 1), 3)
(0.5, 0.5, 1.0)
```
"""
depth(d::Union{Disc{T}, ClosedDisc{T}}, z::Number) where {T} =
    sqrt(float(depth2(d, convert(Complex{T}, z))))

# The square of the depth in a disc, with the operations of the index.
function depth2(d::Union{Disc{Float64}, ClosedDisc{Float64}}, z::ComplexF64)
    inv = 1 / (d.radius isa Root ? nextfloat(sqrt(d.radius.square)) : d.radius)
    return depth2(Record(real(d.center), imag(d.center), inv, 0), real(z), imag(z))
end
depth2(d::Union{Disc, ClosedDisc}, z::Complex) = abs2(z - d.center) / radius2(d)

function depth(b::Box{T}, z::Number) where {T}
    p = convert(Complex{T}, z) - center(b)
    return max(abs(real(p)) / ((b.x1 - b.x0) / 2), abs(imag(p)) / ((b.y1 - b.y0) / 2))
end

function depth(s::Stadium{T}, z::Number) where {T}
    a, b = float(s.a), float(s.b)
    p = float(convert(Complex{T}, z)) - (a / 2 + b / 2)
    u = b / 2 - a / 2
    h, w = abs(u), float(s.width)
    dir = unit(u)
    x, y = abs(dot2(dir, p)), abs(cross(dir, p))
    m = max(h, w)
    hm, wm = h / m, w / m
    wm * x <= hm * y && return y / w
    r = hypot(x, y)
    cx, cy = x / r, y / r
    den = hm * cx + hypot(sqrt(max((wm * cx - hm * cy) * (wm * cx + hm * cy), zero(r))), wm * cy)
    return (r / m) / den
end

function depth(e::BernsteinEllipse{T}, z::Number) where {T}
    ρ = float(e.ρ)
    # In coordinates where the foci are ±1.
    t = 2 * (float(convert(Complex{T}, z)) - center(e)) / (e.b - e.a)
    return hypot(2 * real(t) / (ρ + 1 / ρ), 2 * imag(t) / (ρ - 1 / ρ))
end

function depth(a::Annulus{T}, z::Number) where {T}
    r, R = float(a.inner), float(a.outer)
    return abs(2 * abs(float(convert(Complex{T}, z) - a.center)) - (r + R)) / (R - r)
end

function depth(s::Sector{T}, z::Number) where {T}
    w, p = convert(Complex{T}, z), center(s)
    if w in s
        a, b = abs(w - p), -signeddistance(s, w)
        return a / (a + b)
    end
    return 1 + signeddistance(s, w) / -signeddistance(s, p)
end
depth(u::UnionDomain, z::Number) = minimum(p -> depth(p, z), u.parts)
depth(d::Union{Point, Segment, Polyline}, ::Number) = nointerior(d)

"""
    signeddistance(domain, z)

The distance of `z` from the boundary of the domain, negative inside. The value is
the true distance up to rounding when [`isexactdistance`](@ref)`(domain)`.
Otherwise it is a bound: its sign is right and its size is at most the true
distance.

For a Bernstein ellipse with half axis `B` across the foci and `z` at depth `λ` the
bound is `B (λ - 1)`. For a union it is the least value over the parts, which is
exact outside.

```jldoctest
julia> using PadeTaylor

julia> signeddistance(Box(0, 4, 0, 2), 1 + 1im), signeddistance(Annulus(0, 1, 3), 0)
(-1.0, 1.0)
```
"""
signeddistance(d::Union{Disc, ClosedDisc}, z::Number) = abs(float(z - d.center)) - float(d.radius)
signeddistance(p::Point, z::Number) = abs(float(z - p.z))
signeddistance(s::Segment, z::Number) = segmentdistance(s.a, s.b, z)
signeddistance(s::Stadium, z::Number) = segmentdistance(s.a, s.b, z) - float(s.width)
function signeddistance(b::Box, z::Number)
    x = float(max(b.x0 - real(z), real(z) - b.x1))
    y = float(max(b.y0 - imag(z), imag(z) - b.y1))
    return x > 0 && y > 0 ? hypot(x, y) : max(x, y)
end
function signeddistance(a::Annulus, z::Number)
    ρ = abs(float(z - a.center))
    return max(ρ - float(a.outer), float(a.inner) - ρ)
end
function signeddistance(s::Sector{T}, z::Number) where {T}
    p = float(convert(Complex{T}, z) - s.apex)
    u, v = unit(s.u), unit(s.v)
    r, R = radiusof(s.inner), float(s.outer)
    d = min(segmentdistance(r * u, R * u, p), segmentdistance(r * v, R * v, p))
    left, right = cross(u, p) >= 0, cross(p, v) >= 0
    if s.reflex ? left || right : left && right # over the arcs
        d = min(d, abs(abs(p) - R))
        s.inner === nothing || (d = min(d, abs(abs(p) - r)))
    end
    return convert(Complex{T}, z) in s ? -d : d
end
function signeddistance(e::BernsteinEllipse, z::Number)
    ρ = float(e.ρ)
    B = abs(float(e.b - e.a)) * (ρ - 1 / ρ) / 4
    return B * (depth(e, z) - 1)
end
signeddistance(u::UnionDomain, z::Number) = minimum(p -> signeddistance(p, z), u.parts)
signeddistance(p::Polyline, z::Number) = minimum(s -> signeddistance(s, z), components(p))

function segmentdistance(a::Complex, b::Complex, z::Number)
    p, q = float(z - a), float(z - b)
    u = unit(b - a)
    dot2(u, p) <= 0 && return abs(p)
    dot2(u, q) >= 0 && return abs(q)
    return abs(cross(u, p))
end

"""
    isexactdistance(domain)

Whether [`signeddistance`](@ref) is the true distance rather than a bound.

```jldoctest
julia> using PadeTaylor

julia> isexactdistance(Box(0, 1, 0, 1)), isexactdistance(BernsteinEllipse(-1, 1, 2))
(true, false)
```
"""
isexactdistance(::Union{Domain, Disc}) = true
isexactdistance(::Union{BernsteinEllipse, UnionDomain}) = false

"""
    boundingbox(domain)

A box that contains the domain, tight up to a few units of rounding.

```jldoctest
julia> using PadeTaylor

julia> b = boundingbox(sector(0, 0, 1, 0, π / 2));

julia> isapprox(b.x1, 1) && isapprox(b.y0, 0; atol = 1e-12)
true
```
"""
boundingbox(b::Box{<:AbstractFloat}) = b
function boundingbox(d::Union{Domain{T}, Disc{T}}) where {T}
    closed = d isa Disc ? ClosedDisc(d.center, d.radius) : d
    unit = T === Float64 ? 0 : binexp(sizeof_domain(closed))
    r = foldl(hullof, (bounds(p, unit) for p in components(closed)))
    back(x) = unit == 0 ? x : float(T)(exact(x) * exp2q(unit))
    return Box(back(r.x0), back(r.x1), back(r.y0), back(r.y1))
end

"""
    isdisjoint(domain, disc)

Whether the closed domain and the open disc have no point in common. Exact.
Lean: `Target.gain_iff` for the empty family.

```jldoctest
julia> using PadeTaylor

julia> isdisjoint(Segment(1, 2), Disc(0, 1)), isdisjoint(Segment(0.5, 2), Disc(0, 1))
(true, false)
```
"""
Base.isdisjoint(t::Domain, d::Disc) = !extends(anykind(t, typeof(d)[]), d)
Base.isdisjoint(d::Disc, t::Domain) = isdisjoint(t, d)

"""
    issubset(domain, disc)
    issubset(disc, domain)

Whether the closed domain lies in the open disc, or the open disc in the closed
domain. Exact. The second form needs a connected domain, not a
[`UnionDomain`](@ref) or [`Polyline`](@ref).

```jldoctest
julia> using PadeTaylor

julia> Box(0, 1, 0, 1) ⊆ Disc(0, 1.5), Disc(0, 1) ⊆ Box(-1, 1, -1, 1)
(true, true)
```
"""
Base.issubset(t::Domain, d::Disc) = iscovered(anykind(t, [d]))
function Base.issubset(d::Disc, t::Domain)
    # The disc is connected: it lies in `t` exactly when its centre does and it
    # misses the boundary, that is, all corners and all probes.
    d.center in t || return false
    cover = anykind(t, typeof(d)[])
    survey!(cover, d)
    any(i -> liesin(cover, Vertex(CORNER, 1; piece = i), d), 1:ncorners(t)) && return false
    return !any(
        m -> isexposed(cover, Vertex(PROBE, 0; j = 1, piece = m), d, true, false), 1:nprobes(t)
    )
end
Base.issubset(::Disc, t::Union{UnionDomain, Polyline}) = throw(
    InvalidDomain("Whether a disc lies in $t is not decided. Ask for each connected part.")
)
