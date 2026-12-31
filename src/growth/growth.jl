export cover!

"""
    cover!(A, target; ...)

Grow A towards a point, a collection of points or a closed geometric domain.
A growth strategy chooses germs and makers. Every new piece enters through
[`glue!`](@ref). Methods for new target types may extend this function.
"""
function cover! end

export GrowthReport

"""
    GrowthReport

Result of `cover!`. `covered` records the exact cover test, `added` counts
insertions, `rejected` counts charts that were built and discarded.
`reason` is one of `:covered`, `:limit`, `:stalled`. Partial work stays in
the atlas, and [`coverage`](@ref) can locate an uncovered witness.
"""
struct GrowthReport
    covered::Bool
    added::Int
    rejected::Int
    reason::Symbol
end
iscovered(r::GrowthReport) = r.covered

# Preserve the input geometry. In particular never round a BigFloat
# target to Float64 in order to declare it covered.
function _exact_convert(::Type{T}, z) where {T}
    w = convert(T, z)
    w == z || throw(InvalidDomain("The atlas cannot represent target coordinate $z exactly."))
    return w
end
_target(::Type{T}, z::Number) where {T} = Point(_exact_convert(Complex{T}, z))
function _target(::Type{T}, d::Domain) where {T}
    d isa Domain{T} && return d
    r(x) = _exact_convert(T, x)
    z(x) = _exact_convert(Complex{T}, x)
    d isa Box && return Box(r(d.x0), r(d.x1), r(d.y0), r(d.y1))
    d isa Point && return Point(z(d.z))
    d isa Segment && return Segment(z(d.a), z(d.b))
    d isa ClosedDisc && d.radius isa Real && return ClosedDisc(z(d.center), r(d.radius))
    d isa Polyline && return Polyline(z.(d.vertices))
    d isa UnionDomain && return UnionDomain([_target(T, part) for part in d.parts])
    throw(InvalidDomain("Supply the target in the coordinate type of the atlas ($T)."))
end
_target(::Type{T}, zs::AbstractVector{<:Number}) where {T} = UnionDomain([_target(T, z) for z in zs])
function _disc_cover(A, target)
    isempty(A.other) || throw(ArgumentError("A disc cover requires affine charts on their natural discs."))
    D = eltype(A.index.discs)
    return Cover(_target(numbertype_of(D), target), A.index.discs)
end
coverage(A::Atlas, target) = coverage(_disc_cover(A, target))
iscovered(A::Atlas, target) = iscovered(_disc_cover(A, target))
iscovered(A::Atlas, z::Number) = z in A

# A target away from the seed needs a corridor. Its discs contribute to
# the *same* exact cover test. Thus even a point target can be grown to
# without keeping charts that make no progress along the path.
_anchor(t::Point) = t.z
_anchor(t::Segment) = t.a
_anchor(t::Polyline) = first(t.vertices)
_anchor(t::Domain) = center(t)
function _corridor!(parts, A, target)
    z = _anchor(target)
    z in A && return
    nearest = argmin(c -> abs(center(c) - z), A)
    w = center(nearest)
    w == z || push!(parts, Segment(w, z))
end
function _connect(A, target::Domain{T}) where {T}
    any(c -> center(c) in target, A) && return target
    parts = Domain{T}[target]
    _corridor!(parts, A, target)
    return length(parts) == 1 ? target : UnionDomain(parts)
end
function _connect(A, target::UnionDomain{T}) where {T}
    parts = collect(Domain{T}, target.parts)
    for d in target.parts
        _corridor!(parts, A, d)
    end
    return UnionDomain(parts)
end

# The germ of a chart that lies nearest to w among some points of a polar grid, no
# deeper than the fraction `step` of the germ disc. A germ close to a pole has a large
# state and gives a small chart, so keep a distance from the poles of the chart.
_germ_disc(g) = nothing
_germ_disc(g::Disc) = g
_germ_disc(g::GermDomain) = g.disc
const GERM_GRID = [(f, cispi(k * s / 16)) for f in (1.0, 0.92, 0.84, 0.76, 0.68, 0.6, 0.5, 0.4) for k in 0:8 for s in (k == 0 ? (1,) : (1, -1))]
function _germ_towards(c, w, step)
    g = germ_domain(c)
    d = _germ_disc(g)
    isnothing(d) && return nothing
    x = w - d.center
    iszero(x) && return nothing
    h = min(step * float(d.radius) / abs(x), oftype(step, 1))
    places = [d.center + oftype(h, f) * h * oftype(x, v) * x for (f, v) in GERM_GRID]
    sort!(places; by=z -> abs(z - w))
    for κ in (0.45, 0.3, 0.15, 0.05), z in places
        _clearance(g, z) >= κ * d.radius && z in g && return z
    end
    return nothing
end

# Where to grow next: an exposed test point of the exact cover, on the circle of
# the oldest chart that has one. So the atlas grows in breadth, and its lineages
# stay short. Every circle to the left of `cursor` is covered for good.
function _next_vertex(cover, cursor, blocked)
    while cursor <= length(cover.heads) && cover.heads[cursor] == 0
        cursor += 1
    end
    for k in cursor:length(cover.heads)
        at, best = cover.heads[k], nothing
        while at != 0
            v = cover.nodes[at].vertex
            # A pocket between two discs before a point on one of them.
            v in blocked || (isnothing(best) || v.kind == CROSS && best.kind != CROSS) && (best = v)
            at = cover.nodes[at].next
        end
        isnothing(best) || return best, cursor
    end
    for at in cover.corners
        while at != 0
            v = cover.nodes[at].vertex
            v in blocked || return v, cursor
            at = cover.nodes[at].next
        end
    end
    return nothing, cursor
end

# The chart that gives the state at z with the least total error.
function _parent(A, i, z)
    c = A[i]
    best, g = i, germ_at(A.problem, c, z)
    for j in containing(A, z)
        j == i && continue
        a = A[j]
        a.sheet == c.sheet || continue
        d = germ_domain(a)
        isnothing(d) && continue
        z in d || continue
        candidate = germ_at(A.problem, a, z)
        if _total(candidate.error) < _total(g.error)
            best, g = j, candidate
        end
    end
    return best, g
end

function _child(m::Continuation, A, g, i, ws)
    return makechart(m, A.problem, g; tol=A.tol*A.scale, germ_tol=A.germ_tol*A.scale,
                     value_scale=A.scale, workspace=ws, parent=i)
end
function _child(m, A, g, i, ws)
    return makechart(m, A.problem, g; tol=A.tol*A.scale, germ_tol=A.germ_tol*A.scale)
end
_growth_workspace(m, A, T) = nothing
function _growth_workspace(m::Continuation, A, T)
    g = first(A).germ
    return g isa Germ ? GermWorkspace(A.problem, g, Complex{T}, _jet_order(m)) : JetWorkspace(A.problem, Complex{T}, _jet_order(m))
end

function _nearest_disc(discs, w)
    gap, radius = oftype(float(real(w)), Inf), zero(float(real(w)))
    for d in discs
        r = float(d.radius)
        x = abs(d.center - w) - r
        x < gap && ((gap, radius) = (x, r))
    end
    return gap, radius
end
# A chart that covers w, or one that comes closer to it. The first germ to try is
# the one nearest to w.
const ATTEMPTS = 8
function _chart_towards(A, maker, w, step, cover, ws)
    T = numbertype_of(eltype(A.index.discs))
    gap, radius = _nearest_disc(A.index.discs, w)
    reach = Disc(w, max(gap, zero(T)) + radius / 2)
    places = Tuple{T,Complex{T},Int}[]
    for k in touching(A.index, reach)
        i = A.ids[k]
        z = _germ_towards(A[i], w, step)
        isnothing(z) || push!(places, (abs(z - w), z, i))
    end
    sort!(places; by=first)
    fallback, rejected = nothing, 0
    for (_, z, i) in Iterators.take(places, ATTEMPTS)
        j, g = _parent(A, i, z)
        a = try
            _child(maker, A, g, j, ws)
        catch e
            e isa Union{KernelFailure,UnboundedTail,JetOverflow,SingularGerm} || rethrow()
            rejected += 1
            continue
        end
        a.domain isa Disc || throw(ArgumentError("Growth over a region needs discs from the maker."))
        w in a.domain && return a, rejected
        rejected += 1
        isnothing(fallback) && extends(cover, a.domain) && (fallback = a)
    end
    return fallback, isnothing(fallback) ? rejected : rejected - 1
end

"""
    cover!(A, target; maxcharts=10000, step=0.95, maker=A.maker)

Extend the atlas until its discs cover the target. The exact cover names an exposed point, the
nearest germ of the existing charts is taken (at most the fraction `step` of the germ
disc from the centre of its chart, and clear of poles), and a chart is built there. It enters
the atlas only if it covers the point, or at least a new part of the target or of a
connecting path. Returns a [`GrowthReport`](@ref). Use a number, a vector of
numbers or a closed [`Domain`](@ref) as target. `maxcharts` limits new charts.
"""
function cover!(A::Atlas, target; maxcharts::Integer=10000, step=0.95, maker=A.maker)
    isempty(A) && throw(ArgumentError("Supply a seed chart before growing an atlas."))
    0 < step < 1 && maxcharts >= 0 ||
        throw(ArgumentError("Use 0 < step < 1 and nonnegative maxcharts."))
    T = numbertype_of(eltype(A.index.discs))
    region = _target(T, target)
    target_cover = _disc_cover(A, region)
    iscovered(target_cover) && return GrowthReport(true, 0, 0, :covered)
    isnothing(maker) && throw(ArgumentError("Supply a maker to extend this atlas."))
    connected = _connect(A, region)
    cover = connected === region ? target_cover : _disc_cover(A, connected)
    ws = _growth_workspace(maker, A, T)
    blocked = Set{Vertex}()
    cursor, added, rejected = 1, 0, 0
    while added < maxcharts && !iscovered(target_cover)
        v, cursor = _next_vertex(cover, cursor, blocked)
        isnothing(v) && break
        w = convert(Complex{T}, ExposedPoint(cover, v, anydisc(cover)).value)
        a, failed = _chart_towards(A, maker, w, T(step), cover, ws)
        rejected += failed
        if isnothing(a)
            push!(blocked, v)
            continue
        end
        w in a.domain || extends(cover, a.domain) || (push!(blocked, v); continue)
        glue!(A, a; check=false)
        push!(cover, a.domain)
        cover === target_cover || push!(target_cover, a.domain)
        added += 1
    end
    done = iscovered(target_cover)
    return GrowthReport(done, added, rejected, done ? :covered : added == maxcharts ? :limit : :stalled)
end
