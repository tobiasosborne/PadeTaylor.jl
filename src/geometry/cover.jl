# The exact cover test, maintained under insertion.
#
# A closed target is covered by open discs exactly when a finite set of test
# points is (Lean: `Target.covered_iff`, `Target.coverTests_finite`): the corners
# of the target, the point at angle zero of every circle, the crossings of the
# circles with each other, and their crossings with the boundary of the target.
# The structure keeps the test points that are not covered. Adding a disc removes those inside it and adds
# the uncovered ones on its own circle, and nothing else changes
# (Lean: `Target.exposed_insert`).

@enum Kind::Int8 begin
    CORNER # corner `piece` of component `i`
    BASE   # point at angle zero of circle `i`
    CROSS  # crossing `branch` of circles `i` and `j`
    EDGE   # crossing `branch` of circle `i` with piece `piece` of component `j`
    CENTER # centre of the candidate disc
    NEAR   # point of circle `i` nearest to the centre of the candidate
    PROBE  # probe `piece` of component `j` for the candidate
end

"A test point, described by the curves it lies on."
struct Vertex
    kind::Kind
    branch::Int8
    piece::Int16
    i::Int32
    j::Int32
end
Vertex(kind::Kind, i::Integer; j = 0, piece = 0, branch = 0) = Vertex(kind, branch, piece, i, j)

struct Node
    vertex::Vertex
    next::Int32
end

"""
    Cover(target)
    Cover(target, discs)
    Cover(target, discs; kernel = Exact())

A growing family of open discs and what it leaves uncovered of a closed
[`Domain`](@ref). Add discs with `push!`.

* [`iscovered`](@ref)`(cover)`: whether the whole target is covered, in `O(1)`.
* [`coverage`](@ref)`(cover)`: the same with a witness and the exposed arcs.
* [`extends`](@ref)`(cover, disc)`: whether a disc would cover anything new.

**All answers are exact** for the data as given, for every target type and
number type: floating-point data are read as the binary fractions they are.
Predicates are evaluated in Float64 with rigorous error bounds and, when a sign
is in doubt, in exact arithmetic (rationals, quadratic extensions, and real
roots of quartics for the ellipse). `kernel = Exact()` skips the floating-point
stage.

Adding a disc that touches `m` others costs `O(m + log L)` for finding them and
at most `O(m²)` predicate evaluations, whatever the number of discs already
present; covers grown by gain have bounded `m`.

```jldoctest
julia> using PadeTaylor

julia> cover = Cover(Box(0, 1, 0, 1), [Disc(0, 1), Disc(1, 1)]);

julia> iscovered(cover)
false

julia> push!(cover, Disc(0.5 + 1im, 0.75));

julia> iscovered(cover)
true
```
"""
mutable struct Cover{T, D <: Disc{T}, C <: Domain{T}, K}
    const target::Domain{T}
    const parts::Vector{C}
    const tree::RectTree
    const kernel::K
    const index::DiscIndex{D}
    const heads::Vector{Int32}   # exposed test points on each circle
    const corners::Vector{Int32} # exposed corners of each part
    const nodes::Vector{Node}
    const exposedin::Vector{Int32} # exposed corners and edge crossings of each part
    const roots::Dict{Tuple{Int32, Int32}, Vector{RealRoot}}
    free::Int32
    exposed::Int
    # workspace
    const near::Vector{Int}
    const touched::Vector{Int}
end

Cover(target::Domain{T}, discs::AbstractVector{<:Disc} = Disc{T, T}[]; kernel = Filtered()) where {T} =
    grown(target, components(target), discs, kernel)

# A cover of a target of any kind, by code compiled in advance: about three times slower
# than code of its own for the kind, which takes the compiler a second.
anykind(target::Domain{T}, discs, kernel = Filtered()) where {T} =
    grown(target, convert(Vector{Domain{T}}, components(target)), discs, kernel)
# For a question asked once. The kind is hidden from the compiler, so that the other branch is
# compiled only when it runs.
once(@nospecialize(target::Domain), discs, kernel) =
    length(discs) < 1000 ? anykind(target, discs, kernel) : Cover(target, discs; kernel)

function grown(
        target::Domain{T}, parts::Vector{<:Domain{T}}, discs::AbstractVector{D}, kernel
    ) where {T, D <: Disc}
    numbertype_of(D) === T || throw(
        InvalidDomain(
            "The target has numbers of type $T and the discs of type $(numbertype_of(D)). " *
                "Convert one of them."
        )
    )
    unit = T === Float64 || isempty(parts) ? 0 : binexp(sizeof_domain(target))
    tree = RectTree([bounds(p, unit) for p in parts])
    cover = Cover{T, D, eltype(parts), typeof(kernel)}(
        target, parts, tree, kernel, DiscIndex{D}(unit), Int32[],
        zeros(Int32, length(parts)), Node[], zeros(Int32, length(parts)),
        Dict{Tuple{Int32, Int32}, Vector{RealRoot}}(), 0, 0, Int[], Int[]
    )
    for c in eachindex(parts), i in 1:ncorners(parts[c])
        cover.corners[c] = expose!(cover, cover.corners[c], Vertex(CORNER, c; piece = i))
        cover.exposedin[c] += 1
    end
    foreach(d -> push!(cover, d), discs)
    return cover
end
numbertype_of(::Type{<:Disc{T}}) where {T} = T
numbertype_of(::Type) = Union{}

Base.length(cover::Cover) = length(cover.index.discs)
Base.getindex(cover::Cover, i::Integer) = cover.index.discs[i]
Base.show(io::IO, cover::Cover) = print(
    io, "Cover(", cover.target, ", ", length(cover), " discs, ",
    iscovered(cover) ? "covered" : "$(cover.exposed) test points exposed", ")"
)

"""
    iscovered(cover)
    iscovered(target, discs)
    issubset(target, discs)

Whether the open discs cover the closed target. Exact: see [`Cover`](@ref).
Lean: `Target.covered_iff`, `Target.covered_iff_thin`, `Target.iUnion_covered_iff`.

```jldoctest
julia> using PadeTaylor

julia> iscovered(Segment(0, 2), [Disc(0, 1), Disc(2, 1)])   # 1 is on both circles
false

julia> iscovered(Segment(0, 2), [Disc(0, 1), Disc(2, nextfloat(1.0))])
true
```
"""
iscovered(cover::Cover) = cover.exposed == 0
iscovered(target::Domain, discs::AbstractVector{<:Disc}; kernel = Filtered()) =
    iscovered(once(target, discs, kernel))::Bool
Base.issubset(target::Domain, discs::AbstractVector{<:Disc}) = iscovered(target, discs)

# --- Bounding rectangles of the parts ---------------------------------------------

units(x::Float64, unit::Int) = unit == 0 ? x : inunits(x, unit)
units(x::Real, unit::Int) = inunits(x, unit)
units(r::Root{Float64}, unit::Int) = unit == 0 ? sqrt(r.square) : sqrt(inunits(r.square, 2 * unit))
units(r::Root, unit::Int) = sqrt(inunits(r.square, 2 * unit))
units(z::Complex, unit::Int) = complex(units(real(z), unit), units(imag(z), unit))

"A rectangle that contains the domain, in units of `2^unit`."
bounds(p::Point, u::Int) = (z = units(p.z, u); RectOf((real(z),), (imag(z),)))
bounds(s::Segment, u::Int) = boundsof((units(s.a, u), units(s.b, u)), 0.0)
bounds(s::Stadium, u::Int) = boundsof((units(s.a, u), units(s.b, u)), units(s.width, u))
bounds(b::Box, u::Int) = RectOf((units(b.x0, u), units(b.x1, u)), (units(b.y0, u), units(b.y1, u)))
bounds(d::Union{ClosedDisc, Annulus}, u::Int) = boundsof((units(d.center, u),), units(sizeof_domain(d), u))
function bounds(s::Sector, u::Int)
    c, R = units(s.apex, u), units(s.outer, u)
    r = s.inner === nothing ? 0.0 : units(s.inner, u)
    ends = map(d -> (w = float(exactdir(d)); w / abs(w)), (s.u, s.v))
    zs = ComplexF64[c + ρ * e for ρ in (r, R) for e in ends]
    for k in 0:3
        d = Complex{Int}(im)^k
        inopening(s, d) && push!(zs, c + R * d)
    end
    # The apex may be far away from a sector with a large inner radius.
    return RectOf(real.(zs), imag.(zs), max(abs(real(c)), abs(imag(c)), R))
end
# A direction as a Float64 vector of moderate size.
function exactdir(d::Complex)
    m = max(abs(exact(real(d))), abs(exact(imag(d))))
    return complex(tofloat(exact(real(d)) / m), tofloat(exact(imag(d)) / m))
end
function inopening(s::Sector, d::Complex)
    e = exact(d)
    left, right = cross(exact(s.u), e) >= 0, cross(e, exact(s.v)) >= 0
    return s.reflex ? left || right : left && right
end
function bounds(e::BernsteinEllipse, u::Int)
    a, b, ρ = units(e.a, u), units(e.b, u), tofloat(exact(e.ρ))
    m, h = (a + b) / 2, (b - a) / 2
    A, B = (ρ + 1 / ρ) / 2, (ρ - 1 / ρ) / 2
    wx, wy = hypot(A * real(h), B * imag(h)), hypot(A * imag(h), B * real(h))
    slack = 2.0^-46 * (wx + wy)
    return RectOf(
        (real(m) - wx - slack, real(m) + wx + slack), (imag(m) - wy - slack, imag(m) + wy + slack)
    )
end
boundsof(zs, w) = RectOf(
    (minimum(real, zs) - w, maximum(real, zs) + w), (minimum(imag, zs) - w, maximum(imag, zs) + w)
)

# --- Locating a test point ----------------------------------------------------------

"""
`(status, frame, point)` of a test point. The status says whether the point
exists; it can be `MAYBE` only for `Filtered()`.
"""
@inline function locate(k, cover::Cover, v::Vertex, candidate::Disc)
    discs, parts = cover.index.discs, cover.parts
    if v.kind == CROSS
        f, ρ = circleframe(k, discs[v.i])
        st, p = crossing(f, ρ, discs[v.j].center, discs[v.j].radius, v.branch)
        return st, f, p
    elseif v.kind == EDGE
        f, ρ = circleframe(k, discs[v.i])
        st, p = edgepoint(k, cover, f, ρ, parts[v.j], v)
        return st, f, p
    elseif v.kind == CORNER
        f, p = corner(k, parts[v.i], Int(v.piece))
        return YES, f, p
    elseif v.kind == BASE
        f, ρ = circleframe(k, discs[v.i])
        return YES, f, basepoint(f, ρ)
    elseif v.kind == CENTER
        f = frame(k, candidate.center, candidate.radius)
        return YES, f, origin(f)
    elseif v.kind == NEAR
        f, ρ = circleframe(k, discs[v.i])
        # In doubt whether the centres differ, only exact arithmetic can tell.
        st = coincide(f, candidate.center) ? MAYBE : YES
        return st, f, nearest(f, ρ, candidate.center)
    else
        f, st, p = probe(k, parts[v.j], Int(v.piece), candidate)
        return st, f, p
    end
end

@inline function circleframe(k, d::Disc)
    f = frame(k, d.center, d.radius)
    return f, square_in(f, d.radius)
end

@inline function coincide(f::Frame, c::Complex)
    dx, dy = place(f, c)
    return sgn(square(dx) + square(dy)) == UNKNOWN
end

@inline edgepoint(k, cover, f, ρ, part, v) = crosspiece(f, ρ, part, Int(v.piece), v.branch)
function edgepoint(k, cover, f, ρ, part::BernsteinEllipse, v)
    d = cover.index.discs[v.i]
    fe, ρe = circleframe(Exact(), d)
    x, y, w = boundarycurve(fe, part)
    r = cover.roots[(v.i, v.j)][v.branch]
    k isa Exact && return YES, curvepoint(x, y, w, ρe, r)
    return YES, curvepoint(k, x, y, w, ρ, r, exact(f.scale))
end

"The number of crossings of circle `i` with a piece that have to be looked at."
branches(cover, i, c, part::Domain, m) = (Int8(1), Int8(-1))
function branches(cover, i, c, part::BernsteinEllipse, m)
    d = cover.index.discs[i]
    apart(part, d) && return Int8(1):Int8(0)
    f, ρ = circleframe(Exact(), d)
    roots = realroots(circlequartic(boundarycurve(f, part)..., ρ))
    isempty(roots) || (cover.roots[(Int32(i), Int32(c))] = roots)
    return Int8(1):Int8(length(roots))
end

"""
Whether the circle certainly misses the boundary of the ellipse: with `λ` the
depth of the centre and `B` the smaller half axis, the distance to the boundary
is at least `B |1 - λ|`, because the ellipse contains a disc of radius `B`.
"""
function apart(e::BernsteinEllipse, d::Disc)
    f = frame(Filtered(), d.center, d.radius)
    r = sqrt(square_in(f, d.radius))
    ax, ay = place(f, e.a)
    bx, by = place(f, e.b)
    hx, hy = bx - ax, by - ay
    px, py = -(ax + bx), -(ay + by)
    X, Y = px * hx + py * hy, py * hx - px * hy
    ρ = constant(f, e.ρ)
    ρ2 = square(ρ)
    P, M = square(ρ2 + one_in(f)), square(ρ2 - one_in(f))
    L = square(hx) + square(hy)
    depth2 = twice(twice((square(X) * M + square(Y) * P) * ρ2)) # λ² L² P M
    B = sqrt(L * M) # B, r and λ B in units of 1/(4ρ)
    R = twice(twice(ρ * r))
    sgn(depth2 - L * P * square(B + R)) > 0 && return true
    return sgn(B - R) > 0 && sgn(L * P * square(B - R) - depth2) > 0
end

# --- Is a test point exposed? ---------------------------------------------------------

@inline oncircle(v::Vertex, n::Int) =
    (v.i == n && v.kind != CORNER && v.kind != PROBE && v.kind != CENTER) || (v.kind == CROSS && v.j == n)

# Corners, edge crossings and probes are on the target by construction.
@inline ontarget(v::Vertex) = v.kind == CORNER || v.kind == EDGE || v.kind == PROBE

@inline function intarget(cover::Cover, f, p)
    s = NO
    for c in cover.touched
        part = cover.parts[c]
        isthin(part) && continue
        s = max(s, contains(f, p, part)::Int8)
        s == YES && return YES
    end
    return s
end

"""
Whether the test point `v` exists, lies in the target, in the open candidate
disc if `gated`, and in none of the discs listed in `cover.near`.
"""
function isexposed(cover::Cover, v::Vertex, candidate::Disc, gated::Bool, inside::Bool)
    cover.kernel isa Exact && return isexposed_exact(cover, v, candidate, gated, false)
    k = Filtered()
    st, f, p = locate(k, cover, v, candidate)
    st == NO && return false
    st == MAYBE && return isexposed_exact(cover, v, candidate, gated, false)
    discs = cover.index.discs
    sure = true
    for n in cover.near
        oncircle(v, n) && continue
        s = side(f, p, @inbounds discs[n])
        s == -1 && return false
        sure &= s != UNKNOWN
    end
    if gated
        s = isneg(side(f, p, candidate))
        s == NO && return false
        sure &= s == YES
    end
    if !inside && !ontarget(v)
        s = intarget(cover, f, p)
        s == NO && return false
        sure &= s == YES
    end
    return sure || isexposed_exact(cover, v, candidate, gated, true)
end

@noinline function isexposed_exact(cover::Cover, v::Vertex, candidate::Disc, gated::Bool, filtered::Bool)
    st, f, p = locate(Exact(), cover, v, candidate)
    st == NO && return false
    gated && side(f, p, candidate) >= 0 && return false
    ontarget(v) || intarget(cover, f, p) == YES || return false
    discs = cover.index.discs
    if filtered
        _, g, q = locate(Filtered(), cover, v, candidate)
        for n in cover.near
            (oncircle(v, n) || side(g, q, discs[n]) == 1) && continue
            side(f, p, discs[n]) < 0 && return false
        end
        return true
    end
    return !any(n -> !oncircle(v, n) && side(f, p, discs[n]) < 0, cover.near)
end

"Whether a test point known to exist lies in the open disc `d`."
function liesin(cover::Cover, v::Vertex, d::Disc)
    if !(cover.kernel isa Exact)
        st, f, p = locate(Filtered(), cover, v, d)
        if st == YES
            s = side(f, p, d)
            s == UNKNOWN || return s < 0
        end
    end
    _, f, p = locate(Exact(), cover, v, d)
    return side(f, p, d) < 0
end

# --- Insertion ---------------------------------------------------------------------------

function expose!(cover::Cover, head::Int32, v::Vertex)
    cover.exposed += 1
    at = cover.free
    if at == 0
        push!(cover.nodes, Node(v, head))
        return Int32(length(cover.nodes))
    end
    cover.free = cover.nodes[at].next
    cover.nodes[at] = Node(v, head)
    return at
end

"Drop the test points of a list that lie in `d`; the new head."
function prune!(cover::Cover, head::Int32, d::Disc)
    nodes = cover.nodes
    last, at = Int32(0), head
    while at != 0
        v, next = nodes[at].vertex, nodes[at].next
        if liesin(cover, v, d)
            last == 0 ? (head = next) : (nodes[last] = Node(nodes[last].vertex, next))
            nodes[at] = Node(v, cover.free)
            cover.free = at
            cover.exposed -= 1
            v.kind == CORNER && (cover.exposedin[v.i] -= Int32(1))
            v.kind == EDGE && (cover.exposedin[v.j] -= Int32(1))
        else
            last = at
        end
        at = next
    end
    return head
end

"Fill the workspace with the discs that touch `d` and the live parts it may meet."
function survey!(cover::Cover, d::Disc)
    touching!(cover.near, cover.index, d)
    empty!(cover.touched)
    box = Rect(hull(cover.index, d)...)
    meeting!(cover.touched, cover.tree, box)
    # Far inside a box no test point needs to be compared with the box.
    return any(c -> deepinside(cover.parts[c], cover.tree.rects[cover.tree.leaf[c]], box), cover.touched)
end
deepinside(::Domain, ::Rect, ::Rect) = false
function deepinside(::Box, r::Rect, q::Rect)
    # `r` is the box with a slack of 2⁻⁴⁶ of its coordinates plus `TINY` added on each side.
    slack = 2.0^-44 * max(abs(r.x0), abs(r.x1), abs(r.y0), abs(r.y1)) + 4 * TINY
    return r.x0 + slack < q.x0 && q.x1 < r.x1 - slack && r.y0 + slack < q.y0 && q.y1 < r.y1 - slack
end

"""
    push!(cover, disc)

Add an open disc to the family. Lean: `Target.exposed_insert`.
"""
function Base.push!(cover::Cover{T, D}, disc::Disc) where {T, D}
    d = convert(D, disc)
    # The index goes first: it rejects discs it cannot represent.
    push!(cover.index, d)
    k = length(cover.index.discs)
    push!(cover.heads, 0)
    inside = survey!(cover, d)
    near = cover.near
    deleteat!(near, searchsorted(near, k))
    for i in near
        cover.heads[i] == 0 || (cover.heads[i] = prune!(cover, cover.heads[i], d))
    end
    isempty(cover.touched) && return cover
    solid = false
    for c in cover.touched
        part = cover.parts[c]
        cover.corners[c] == 0 || (cover.corners[c] = prune!(cover, cover.corners[c], d))
        solid |= !isthin(part)
        inside && !isthin(part) && continue
        edges!(cover, part, k, c, d)
    end
    if solid
        v = Vertex(BASE, k)
        isexposed(cover, v, d, false, inside) && (cover.heads[k] = expose!(cover, cover.heads[k], v))
        for i in near, σ in (Int8(1), Int8(-1))
            v = Vertex(CROSS, k; j = i, branch = σ)
            isexposed(cover, v, d, false, inside) && (cover.heads[k] = expose!(cover, cover.heads[k], v))
        end
    end
    for c in cover.touched
        # Covered thin parts stay covered and are never looked at again.
        isthin(cover.parts[c]) && cover.exposedin[c] == 0 && switchoff!(cover.tree, c)
    end
    return cover
end

function edges!(cover::Cover, part, k::Int, c::Int, d::Disc)
    for m in 1:npieces(part), σ in branches(cover, k, c, part, m)
        v = Vertex(EDGE, k; j = c, piece = m, branch = σ)
        if isexposed(cover, v, d, false, false)
            cover.heads[k] = expose!(cover, cover.heads[k], v)
            cover.exposedin[c] += Int32(1)
        end
    end
    return
end

# --- Gain ----------------------------------------------------------------------------------

"""
    extends(cover, disc)

Whether the open disc covers a point of the target that is not covered yet. The
discs of the cover do not change, but its workspace does: one task at a time may
ask a cover. Exact; the cost is that of an insertion.
Lean: `Target.gain_iff`, `Target.gain_iff_thin`.

```jldoctest
julia> using PadeTaylor

julia> cover = Cover(Segment(0, 2), [Disc(0, 1)]);

julia> extends(cover, Disc(0, 0.5)), extends(cover, Disc(0.5, 1))
(false, true)
```
"""
extends(cover::Cover, disc::Disc) = gainvertex(cover, disc) !== nothing

"""
    gain(cover, disc)

A point of the target that the disc would newly cover, as an
[`ExposedPoint`](@ref), or `nothing` if there is none.

```jldoctest
julia> using PadeTaylor

julia> cover = Cover(Segment(0, 2), [Disc(0, 1)]);

julia> gain(cover, Disc(0, 0.5)) === nothing
true

julia> gain(cover, Disc(2, 0.5)).value
2.0 + 0.0im
```
"""
function gain(cover::Cover{T, D}, disc::Disc) where {T, D}
    v = gainvertex(cover, disc)
    return v === nothing ? nothing : ExposedPoint(cover, v, convert(D, disc))
end

function gainvertex(cover::Cover{T, D}, disc::Disc) where {T, D}
    d = convert(D, disc)
    inside = survey!(cover, d)
    isempty(cover.touched) && return nothing
    solid = any(c -> !isthin(cover.parts[c]), cover.touched)
    if solid
        v = Vertex(CENTER, 0)
        isexposed(cover, v, d, true, inside) && return v
    end
    for i in cover.near
        v = firstinside(cover, cover.heads[i], d)
        v === nothing || return v
    end
    for c in cover.touched
        v = firstinside(cover, cover.corners[c], d)
        v === nothing || return v
        part = cover.parts[c]
        inside && !isthin(part) && continue
        for m in 1:nprobes(part)
            v = Vertex(PROBE, 0; j = c, piece = m)
            isexposed(cover, v, d, true, false) && return v
        end
    end
    if solid
        for i in cover.near
            v = Vertex(NEAR, i)
            isexposed(cover, v, d, true, inside) && return v
        end
    end
    return nothing
end

function firstinside(cover::Cover, at::Int32, d::Disc)
    while at != 0
        n = cover.nodes[at]
        liesin(cover, n.vertex, d) && return n.vertex
        at = n.next
    end
    return nothing
end
