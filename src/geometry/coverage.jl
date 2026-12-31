# What is uncovered, and why.

"""
    ExposedPoint

A point of a target that no disc of a cover contains, with a certificate.

* `value`: the point, rounded.
* `discs`: the numbers of discs whose circles the point is known to lie on.
* `point in disc` and `point in domain` are decided for the exact point, not
  for the rounded value, so the claim can be checked against every disc.

```jldoctest
julia> using PadeTaylor

julia> discs = [Disc(0, 1), Disc(2, 1)];

julia> p = coverage(Segment(0, 2), discs).witness;

julia> p.value, any(d -> p in d, discs), p in Segment(0, 2)
(1.0 + 0.0im, false, true)
```
"""
struct ExposedPoint{T <: AbstractFloat}
    value::Complex{T}
    discs::Vector{Int}
    vertex::Vertex
    frame::Frame{Exact64, Nothing}
    lifted::Lifted
end

function ExposedPoint(cover::Cover{T}, v::Vertex, candidate::Disc) where {T}
    _, f, p = locate(Exact(), cover, v, candidate)
    discs = v.kind == CROSS ? Int[v.i, v.j] : v.kind in (BASE, EDGE, NEAR) ? Int[v.i] : Int[]
    return ExposedPoint(cover, v, f, p, discs)
end
function ExposedPoint(::Cover{T}, v::Vertex, f, p, discs) where {T}
    F = float(T)
    # A coordinate that vanishes has no leading digits to wait for: enough is enough.
    bits = precision(F) + 64
    coarse(a) = width(a) * exp2q(precision(F) + 8) > abs(mid(a))
    x, y = enclose(f, p, bits)
    while (coarse(x) || coarse(y)) && bits < 8 * precision(F) + 512
        bits *= 2
        x, y = enclose(f, p, bits)
    end
    return ExposedPoint{F}(complex(nearestin(F, mid(x)), nearestin(F, mid(y))), discs, v, f, p)
end

nearestin(::Type{Float64}, x::Exact64) = tofloat(x)
nearestin(::Type{F}, x::Exact64) where {F} = F(x)

"Enclosures of the two coordinates of a point."
function enclose(f::Frame, p::Lifted, bits::Int)
    p = refined(p, bits)
    w = enclose(p.w, bits)
    0 in w && return enclose(f, p, 2 * bits)
    return enclose(p.x, bits) / w + real(f.origin), enclose(p.y, bits) / w + imag(f.origin)
end

Base.in(p::ExposedPoint, d::Disc) = side(p.frame, p.lifted, d) < 0
Base.in(p::ExposedPoint, d::Domain) = contains(p.frame, p.lifted, d) == YES
function Base.show(io::IO, p::ExposedPoint)
    print(io, "ExposedPoint(", p.value)
    isempty(p.discs) || print(io, ", on the circle", length(p.discs) > 1 ? "s" : "", " of ", join(p.discs, ", "))
    return print(io, ")")
end

"""
    ExposedArc

A closed arc of the circle of disc number `disc` that lies in the target and in
no disc of the cover, run counterclockwise from `from` to `to`. If `full` is
true the whole circle is exposed; if `from` and `to` are the same point, only
that point is.

```jldoctest
julia> using PadeTaylor

julia> arc = only(coverage(ClosedDisc(0, 2), [Disc(0, 1)]).arcs);

julia> arc.disc, arc.full
(1, true)
```
"""
struct ExposedArc{T <: AbstractFloat}
    disc::Int
    from::ExposedPoint{T}
    to::ExposedPoint{T}
    full::Bool
end
ispoint(a::ExposedArc) = !a.full && a.from === a.to
function Base.show(io::IO, a::ExposedArc)
    print(io, "ExposedArc(disc ", a.disc, ": ")
    a.full ? print(io, "whole circle") : ispoint(a) ? print(io, "point ", a.from.value) :
        print(io, a.from.value, " to ", a.to.value)
    return print(io, ")")
end

"""
    Coverage

The answer of [`coverage`](@ref): [`Covered`](@ref) or [`NotCovered`](@ref).

```jldoctest
julia> using PadeTaylor

julia> coverage(Point(0), [Disc(0, 1)]) isa Coverage
true
```
"""
abstract type Coverage end

"""
    Covered()

Every point of the target lies in one of the open discs.

```jldoctest
julia> using PadeTaylor

julia> coverage(Point(0), [Disc(0, 1)])
Covered()
```
"""
struct Covered <: Coverage end

"""
    NotCovered

* `witness`: a point of the target in no disc.
* `arcs`: every maximal exposed arc of every disc. They bound the uncovered
  part of the target from the side of the cover.
* `corners`: the uncovered corners of the target (for a target without corners,
  one point of its boundary).

```jldoctest
julia> using PadeTaylor

julia> c = coverage(Box(0, 1, 0, 1), [Disc(0, 1)]);

julia> length(c.arcs), length(c.corners)
(1, 3)
```
"""
struct NotCovered{T <: AbstractFloat} <: Coverage
    witness::ExposedPoint{T}
    arcs::Vector{ExposedArc{T}}
    corners::Vector{ExposedPoint{T}}
end
Base.show(io::IO, c::NotCovered) = print(
    io, "NotCovered(", c.witness, ", ", length(c.arcs), " exposed arcs, ",
    length(c.corners), " exposed corners)"
)

"""
    exposed(cover)

All uncovered test points of a cover, as [`ExposedPoint`](@ref)s: empty exactly
when the target is covered. Lean: `Target.covered_iff_exposed_eq_empty`.

```jldoctest
julia> using PadeTaylor

julia> [p.value for p in exposed(Cover(Segment(0, 2), [Disc(0, 1)]))]
2-element Vector{ComplexF64}:
 2.0 + 0.0im
 1.0 + 0.0im
```
"""
function exposed(cover::Cover{T}) where {T}
    out = ExposedPoint{float(T)}[]
    for head in Iterators.flatten((cover.corners, cover.heads))
        eachvertex(v -> push!(out, ExposedPoint(cover, v, anydisc(cover))), cover, head)
    end
    return out
end
function eachvertex(f, cover::Cover, at::Int32)
    while at != 0
        f(cover.nodes[at].vertex)
        at = cover.nodes[at].next
    end
    return
end
# Test points kept by a cover do not refer to a candidate; any disc will do.
anydisc(cover::Cover{T}) where {T} =
    isempty(cover.index.discs) ? Disc(zero(Complex{T}), one(T)) : first(cover.index.discs)

"""
    coverage(cover)
    coverage(target, discs)

Whether the target is covered, and if not, a witness and all exposed arcs:
[`Covered`](@ref) or [`NotCovered`](@ref). Exact, like [`iscovered`](@ref).

```jldoctest
julia> using PadeTaylor

julia> coverage(Box(0, 1, 0, 1), [Disc(0.5 + 0.5im, 0.7)])
NotCovered(ExposedPoint(0.0 + 0.0im), 4 exposed arcs, 4 exposed corners)
```
"""
coverage(target::Domain, discs::AbstractVector{<:Disc}; kernel = Filtered()) =
    coverage(once(target, discs, kernel))
function coverage(cover::Cover{T}) where {T}
    iscovered(cover) && return Covered()
    F = float(T)
    corners = ExposedPoint{F}[]
    for head in cover.corners
        eachvertex(v -> push!(corners, ExposedPoint(cover, v, anydisc(cover))), cover, head)
    end
    reverse!(corners) # the lists run backwards
    # Circles that carry an exposed test point, on either side of a crossing.
    circles = Set{Int}()
    witness = nothing
    for head in cover.heads
        eachvertex(cover, head) do v
            witness === nothing && (witness = v)
            push!(circles, v.i)
            v.kind == CROSS && push!(circles, v.j)
        end
    end
    arcs = ExposedArc{F}[]
    for i in sort!(collect(circles))
        append!(arcs, exposedarcs(cover, i))
    end
    first_exposed = isempty(corners) ?
        ExposedPoint(cover, witness::Vertex, anydisc(cover)) : first(corners)
    return NotCovered{F}(first_exposed, arcs, corners)
end

# --- Exposed arcs of one circle ------------------------------------------------------------

# The exposed part of circle `i` is a finite union of closed arcs. Its ends are
# among the exposed test points on the circle. These are sorted by angle, and
# each gap between neighbours is decided at one exact interior point.
function exposedarcs(cover::Cover{T}, i::Int) where {T}
    F = float(T)
    d = cover.index.discs[i]
    survey!(cover, d)
    f, _ = circleframe(Exact(), d)
    points = ExposedPoint{F}[]
    consider(v) = isexposed(cover, v, d, false, false) && push!(points, ExposedPoint(cover, v, d))
    solid = any(c -> !isthin(cover.parts[c]), cover.touched)
    if solid
        for j in cover.near, σ in (Int8(1), Int8(-1))
            j == i || consider(Vertex(CROSS, i; j, branch = σ))
        end
    end
    for c in cover.touched
        part = cover.parts[c]
        for m in 1:npieces(part), σ in branches(cover, i, c, part, m)
            consider(Vertex(EDGE, i; j = c, piece = m, branch = σ))
        end
        # A corner matters when it lies on this circle.
        for m in 1:ncorners(part)
            v = Vertex(CORNER, c; piece = m)
            _, g, p = locate(Exact(), cover, v, d)
            side(g, p, d) == 0 && consider(v)
        end
    end
    out = ExposedArc{F}[]
    if isempty(points)
        v = Vertex(BASE, i)
        if solid && isexposed(cover, v, d, false, false)
            p = ExposedPoint(cover, v, d)
            push!(out, ExposedArc{F}(i, p, p, true))
        end
        return out
    end
    points, turns = bydirection(cover, points, d)
    n = length(points)
    open = [solid && gapexposed(cover, d, turns, k) for k in 1:n] # after point k
    if all(open)
        # Isolated coverings of single points cannot happen: the rest is a full circle.
        push!(out, ExposedArc{F}(i, points[1], points[1], true))
        return out
    end
    # Start behind a covered gap and join the exposed gaps.
    start = mod1(findfirst(!, open) + 1, n)
    k = 0
    while k < n
        a = mod1(start + k, n)
        b = a
        while open[b]
            b = mod1(b + 1, n)
            k += 1
        end
        push!(out, ExposedArc{F}(i, points[a], points[b], false))
        k += 1
    end
    return out
end

"Enclosures of the coordinates relative to the centre of `d` in units of its radius."
relative(p::ExposedPoint, d::Disc, bits::Int) = relative(p.frame, p.lifted, d, bits)
function relative(f::Frame, p::Lifted, d::Disc, bits::Int)
    x, y = enclose(f, p, bits)
    r = sqrt(Span(exactsquare(d.radius), bits))
    return (x + -exact(real(d.center))) / r, (y + -exact(imag(d.center))) / r
end

"""
A measure of the angle of a vector, from 0 up to 4, by arithmetic alone: a quarter turn is
1, and in the first quarter it is `y / (x + y)`. Near the unit circle it moves by at most
`4/3 (|dx| + |dy|)`.
"""
function turn(x::Exact64, y::Exact64)
    y >= 0 && x > 0 && return y / (x + y)
    x <= 0 && y > 0 && return 1 - x / (y - x)
    y <= 0 && x < 0 && return 2 + y / (x + y)
    return 3 + x / (x - y)
end

"""
Sort points of a circle by [`turn`](@ref) and drop repetitions. Different points are
told apart by raising the precision until their enclosures separate; equal ones are
recognised by `samepoint`, which is exact.
"""
function bydirection(cover::Cover, points::Vector{<:ExposedPoint}, d::Disc)
    kept = empty(points)
    for p in points
        any(q -> samepoint(cover, p, q, d), kept) || push!(kept, p)
    end
    bits = 128
    while true
        places = [relative(p, d, bits) for p in kept]
        # The error of a turn is less than this: points are at the middle of their enclosures.
        error = maximum(((x, y),) -> width(x) + width(y), places)
        if error < 1 // 4
            turns = [turn(mid(x), mid(y)) for (x, y) in places]
            order = sortperm(turns)
            sorted = turns[order]
            # A point next to the cut at 0 may be put on either side of it. That is
            # harmless: only the cyclic order is used.
            minimum(k -> gapafter(sorted, k), eachindex(sorted)) > 16 * error && return kept[order], sorted
        end
        bits *= 2
    end
    return
end
gapafter(turns, k) = k == length(turns) ? turns[1] + 4 - turns[k] : turns[k + 1] - turns[k]

# --- Equality of algebraic points -------------------------------------------------------------

"The number `p` in the tower of extensions of `p` built over the field of `q`."
liftover(p::Exact64, q::Exact64) = p
liftover(p::Exact64, q::Surd) = Surd(liftover(p, q.a), zero(q.a), q.d)
liftover(p::Surd, q::Scalar) = Surd(liftover(p.a, q), liftover(p.b, q), liftover(p.d, q))

"Whether the two points of the circle of `d` are the same. Exact."
function samepoint(cover::Cover, p::ExposedPoint, q::ExposedPoint, d::Disc)
    q.lifted isa Lifted{AtRoot} && return sameroot(cover, p, q, d)
    p.lifted isa Lifted{AtRoot} && return sameroot(cover, q, p, d)
    a, b = p.lifted, q.lifted
    shift = p.frame.origin - q.frame.origin
    w = liftover(a.w, b.w)
    agree(x, y, o) = sgn((liftover(x, b.w) + w * o) * b.w - w * y) == 0
    return agree(a.x, b.x, real(shift)) && agree(a.y, b.y, imag(shift))
end

"""
Whether `p` is the point `q` of an ellipse. If `p` is on that ellipse it is one of finitely many
known points, and raising the precision singles out which.
"""
function sameroot(cover::Cover, p::ExposedPoint, q::ExposedPoint, d::Disc)
    ellipse = cover.parts[q.vertex.j]
    ellipseform(p.frame, p.lifted, ellipse) == 0 || return false
    f, ρ = circleframe(Exact(), d)
    x, y, w = boundarycurve(f, ellipse)
    known = Lifted[curvepoint(x, y, w, ρ, r) for r in cover.roots[(q.vertex.i, q.vertex.j)]]
    # The vertex that the parameter reaches at infinity only.
    push!(known, Lifted(x[3], y[3], w[3], zero(Exact64)))
    bits = 128
    while true
        at, places = relative(p, d, bits), [relative(f, t, d, bits) for t in known]
        near = findall(t -> meet(at[1], t[1]) && meet(at[2], t[2]), places)
        length(near) == 1 && return only(near) == q.vertex.branch
        bits *= 2
    end
    return
end

"Whether the open gap after point number `k` is exposed, tested at an exact point in it."
function gapexposed(cover::Cover, d::Disc, turns::Vector{Exact64}, k::Int)
    gap = gapafter(turns, k)
    quarter, s = fldmod(mod(turns[k] + gap / 2, 4), 1)
    # A rational point of the unit circle in that direction. The tangent of half the angle
    # needs a root, and enough digits to stay in the middle of the gap.
    bits = max(8 - binexp(gap), 8)
    t = s / (1 - s + mid(sqrt(Span((1 - s)^2 + s^2, bits))))
    u = complex(1 - t^2, 2t) * Complex{Int}(im)^Int(quarter)
    f, ρ = circleframe(Exact(), d)
    p = onray(f, ρ, (real(u), imag(u)))
    intarget(cover, f, p) == YES || return false
    return !any(j -> side(f, p, cover.index.discs[j]) < 0, cover.near)
end
