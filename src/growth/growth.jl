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
insertions, `rejected` counts proposals discarded after popping the queue.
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

include("frontier.jl")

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

function _propose!(queue, A, i, level, ring, step, target)
    c = A[i]
    g = germ_domain(c)
    g isa Disc || return
    h = step * float(g.radius)
    iszero(h) && return
    for v in ring
        z = g.center + h*v
        z in g || continue
        distance = signeddistance(target, z)
        distance < float(c.domain.radius) || continue
        # The outward probe is a priority, never a proof of gain.
        probe = z + float(c.domain.radius)*v
        penalty = probe in A ? 1 : 0
        score = penalty + Float64(max(0, distance) / h)
        _enqueue!(queue, Proposal(z, i, level, score))
    end
end

function _parent(A, p)
    best = p.source
    c = A[best]
    e = error_at(c, p.z)
    for i in containing(A, p.z)
        a = A[i]
        a.sheet == c.sheet || continue
        g = germ_domain(a)
        isnothing(g) && continue
        p.z in g || continue
        candidate = error_at(a, p.z)
        if candidate < e
            best, e = i, candidate
        end
    end
    return best
end

function _child(m::Continuation, A, g, i, ws)
    return makechart(m, A.problem, g; tol=A.tol*A.scale, germ_tol=A.germ_tol*A.scale,
                     workspace=ws, parent=i)
end
function _child(m, A, g, i, ws)
    return makechart(m, A.problem, g; tol=A.tol*A.scale, germ_tol=A.germ_tol*A.scale)
end
_growth_workspace(m, A, T) = nothing
_growth_workspace(m::Continuation, A, T) = JetWorkspace(A.problem, Complex{T}, m.order)

"""
    cover!(A, target; maxcharts=10000, directions=10, step=0.72, maker=A.maker)

Expand a front of proposals inside the germination discs. A proposal is
accepted only if its actual read disc adds a point of the target or of a
connecting path. Returns a [`GrowthReport`](@ref). Use a number, a vector of
numbers or a closed [`Domain`](@ref) as target. `maxcharts` limits new charts.
"""
function cover!(A::Atlas, target; maxcharts::Integer=10000, directions::Integer=10,
                step=0.72, maker=A.maker)
    isempty(A) && throw(ArgumentError("Supply a seed chart before growing an atlas."))
    0 < step < 1 && directions >= 3 && maxcharts >= 0 ||
        throw(ArgumentError("Use 0 < step < 1, at least three directions and nonnegative maxcharts."))
    T = numbertype_of(eltype(A.index.discs))
    region = _target(T, target)
    target_cover = _disc_cover(A, region)
    iscovered(target_cover) && return GrowthReport(true, 0, 0, :covered)
    isnothing(maker) && throw(ArgumentError("Supply a maker to extend this atlas."))
    connected = _connect(A, region)
    cover = connected === region ? target_cover : _disc_cover(A, connected)
    queue = Proposal{Complex{T}}[]
    ring = [cispi(T(2k) / T(directions)) for k in 0:(directions-1)]
    for i in eachindex(A.charts)
        _propose!(queue, A, i, 1, ring, T(step), connected)
    end
    ws = _growth_workspace(maker, A, T)
    added, rejected = 0, 0
    while !isempty(queue) && added < maxcharts && !iscovered(target_cover)
        p = _take!(queue)
        rejected += 1
        i = _parent(A, p)
        c = A[i]
        # An upper guess for growth, used only to avoid building charts
        # deep in the interior. The actual disc is tested again below.
        extends(cover, Disc(p.z, 2 * float(c.domain.radius))) || continue
        g = germ_at(A.problem, c, p.z)
        a = try
            _child(maker, A, g, i, ws)
        catch e
            e isa Union{KernelFailure,UnboundedTail,JetOverflow,SingularGerm} || rethrow()
            continue
        end
        a.domain isa Disc || throw(ArgumentError("The disc front needs a disc from the maker."))
        extends(cover, a.domain) || continue
        glue!(A, a; check=false)
        push!(cover, a.domain)
        cover === target_cover || push!(target_cover, a.domain)
        added += 1
        rejected -= 1
        _propose!(queue, A, length(A), p.generation+1, ring, T(step), connected)
    end
    done = iscovered(target_cover)
    return GrowthReport(done, added, rejected, done ? :covered : added == maxcharts ? :limit : :stalled)
end
