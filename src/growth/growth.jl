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
`reason` is one of `:covered`, `:limit`, `:exhausted`, `:stalled`. Exhausted means that the errors
which the germs inherited have used up the read tolerance: a smaller `germ_tol` leads farther. Partial work stays in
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
    # Charts on other domains do not count, so the test is sufficient with them.
    isempty(A.ids) && throw(ArgumentError("A disc cover requires affine charts on their natural discs."))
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
    w = argmin(c -> abs(c - z), d.center for d in A.index.discs)
    w == z || push!(parts, Segment(w, z))
end
function _connect(A, target::Domain{T}) where {T}
    any(d -> d.center in target, A.index.discs) && return target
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

include("divisors.jl")

# The germs of a chart that lie nearest to w among some points of a polar grid, no
# deeper than the fraction `step` of the germ disc. A germ close to a pole has a large
# state and gives a small chart, so keep a distance from the poles of the chart, and from
# the zeros of the divisors of the equation.
_germ_disc(g) = nothing
_germ_disc(g::Disc) = g
_germ_disc(g::GermDomain) = g.disc
const GERM_GRID = [(f, cispi(k * s / 16)) for f in (1.0, 0.92, 0.84, 0.76, 0.68, 0.6, 0.5, 0.4) for k in 0:8 for s in (k == 0 ? (1,) : (1, -1))]
# When those have led nowhere, the whole germ disc. Next to a singular value of the equation its side towards w may be too close to a divisor, and a germ
# from deeper inside gives a chart that reaches w.
const WHOLE_GRID = [GERM_GRID; [(f, cispi(s * k / 16)) for f in (1.0, 0.8, 0.6, 0.4) for k in 9:16 for s in (k == 16 ? (1,) : (1, -1))]; [(f, cispi(k / 8)) for f in (0.3, 0.2, 0.1) for k in 0:15]]
const AXIS_GRID = [(f, 1.0 + 0.0im) for f in 1.0:-0.02:0.1] # for germs on the real axis
const CLEARANCES = (0.45, 0.3, 0.15, 0.05)
# Which clearance a distance meets, one more than their number if none.
function _clearance_level(δ, R)
    for (k, κ) in enumerate(CLEARANCES)
        δ >= κ * R && return k
    end
    return length(CLEARANCES) + 1
end
# The first place for each clearance, in units of R, that no larger clearance already gave, or all of them.
_germs_towards!(out, A, i, w, step, divisors, R, all_places=false, grid=GERM_GRID, within=(zero(R), R * Inf)) =
    _germs_of_chart!(out, A[i], A.problem, i, w, step, divisors, R, all_places, grid, within)
function _germs_of_chart!(out, c, eq, i, w, step, divisors, R, all_places, grid, within)
    g = germ_domain(c)
    d = _germ_disc(g)
    isnothing(d) && return
    x = w - d.center
    iszero(x) && return
    h = min(step * float(d.radius) / abs(x), oftype(step, 1))
    places = [d.center + oftype(h, f) * h * oftype(x, v) * x for (f, v) in grid]
    sort!(places; by=z -> abs(z - w))
    level = length(CLEARANCES) + 1
    for z in places
        within[1] <= abs(z - w) < within[2] || continue
        k = _clearance_level(_clearance(g, z), R)
        k <= length(CLEARANCES) && (k < level || all_places) && z in g || continue
        if !isnothing(divisors)
            δ = _divisor_distance(divisors, ComplexF64(z), _components_at(eq, c, z), 1e-6 * Float64(d.radius))
            k = max(k, _clearance_level(δ, R))
            k <= length(CLEARANCES) && (k < level || all_places) || continue
        end
        push!(out, (k, abs(z - w), z, i))
        level = k
        level == 1 && !all_places && break
    end
    return
end

# Where to grow next: an exposed test point of the exact cover, on the circle of the chart
# with the least inherited error. So a region is entered along the lineage in which
# neighbouring solutions diverge least, and an unstable sector comes last, from its nearest side.
# Errors only grow along a lineage, as distances do in Dijkstra's algorithm.
struct Frontier
    heap::Vector{Tuple{Float64,Int}} # inherited error and disc
end
Frontier() = Frontier(Tuple{Float64,Int}[])
_inherited(c) = c.germ isa Germ ? Float64(_total(c.germ.error)) : 0.0
# A chart that comes from no germ has its whole error at the edge.
_priority(A, c) = _from_germ(c) ? _inherited(c) : Float64(A.tol * A.scale)
_from_germ(c) = c.germ isa Germ
function Base.push!(f::Frontier, x::Tuple{Float64,Int})
    h = f.heap
    push!(h, x)
    k = length(h)
    while k > 1 && h[k] < h[k ÷ 2]
        h[k], h[k ÷ 2] = h[k ÷ 2], h[k]
        k ÷= 2
    end
    return f
end
function Base.pop!(f::Frontier)
    h = f.heap
    top, x = first(h), pop!(h)
    isempty(h) && return top
    h[1] = x
    k = 1
    while 2k <= length(h)
        j = 2k < length(h) && h[2k + 1] < h[2k] ? 2k + 1 : 2k
        h[j] < h[k] || break
        h[j], h[k] = h[k], h[j]
        k = j
    end
    return top
end
Base.isempty(f::Frontier) = isempty(f.heap)

# About where a test point lies, for choosing between points.
function _approximate_place(cover::Cover, v)
    st, f, p = locate(Filtered(), cover, v, anydisc(cover))
    # Circles that hardly cross say little about where.
    st == YES && p.w.v > 0 || return nothing
    s = f.scale isa Float64 ? f.scale : tofloat(f.scale)
    e = max(p.x.e, p.y.e) / p.w.v / s
    return complex(Float64(real(f.origin)) + p.x.v / p.w.v / s, Float64(imag(f.origin)) + p.y.v / p.w.v / s), e
end
function _location(cover::Cover{T}, v) where {T}
    # For a corner, v.i indexes the target components. Even a single
    # starting disc may have a corridor and a point as separate targets.
    if T === Float64 && v.kind != CORNER
        x = _approximate_place(cover, v)
        isnothing(x) || last(x) > 1e-12 * Float64(cover.index.discs[max(v.i, 1)].radius) || return first(x)
    end
    return convert(Complex{T}, ExposedPoint(cover, v, anydisc(cover)).value)
end

# The exposed points at which one round builds charts: in the order of the frontier, and so far apart
# that their charts will hardly cover each other's points. The choice depends on the atlas
# and `n` only.
const ERROR_SPREAD = 10
const SPACING = 1.5 # in radii of the discs
function _round(cover, frontier, blocked, n, small)
    out, places, seen = Vertex[], Tuple{ComplexF64,Float64}[], Tuple{Float64,Int}[]
    least = -1.0
    while !isempty(frontier) && length(out) < n && length(seen) < 8n
        # Points with far larger errors wait: a better lineage may reach them.
        isempty(out) || first(first(frontier.heap)) <= ERROR_SPREAD * least || break
        x = pop!(frontier)
        isempty(out) && (least = first(x))
        k = last(x)
        at, open = cover.heads[k], false
        # Discs from a series are far larger than the charts that will lie next to them.
        R = small(k) ? Float64(cover.index.discs[k].radius) : 0.0
        for crossing in (true, false) # a pocket between two discs before a point on one of them
            at = cover.heads[k]
            while at != 0 && length(out) < n
                v = cover.nodes[at].vertex
                at = cover.nodes[at].next
                v in blocked && continue
                open = true
                (v.kind == CROSS) == crossing || continue
                w = _approximate_place(cover, v)
                z = isnothing(w) ? ComplexF64(_location(cover, v)) : first(w)
                all(((y, r),) -> abs(y - z) > SPACING * (r + R) / 2, places) || continue
                push!(out, v)
                push!(places, (z, R))
            end
        end
        # The exposed points of a circle only ever disappear.
        open && push!(seen, x)
    end
    foreach(x -> push!(frontier, x), seen)
    isempty(out) || return out
    for at in cover.corners
        while at != 0
            v = cover.nodes[at].vertex
            v in blocked || return push!(out, v)
            at = cover.nodes[at].next
        end
    end
    return out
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
    return g isa Germ ? GermWorkspace(A.problem, g, T, _jet_order(m)) : JetWorkspace(A.problem, T, _jet_order(m))
end

# From a real seed to a target on the real axis, all germs are real and so is the arithmetic.
_on_axis(d::Point) = iszero(imag(d.z))
_on_axis(d::Segment) = iszero(imag(d.a)) && iszero(imag(d.b))
_on_axis(d::Polyline) = all(z -> iszero(imag(z)), d.vertices)
_on_axis(d::UnionDomain) = all(_on_axis, d.parts)
_on_axis(d::Domain) = false
_real_seed(A) = (g = first(A).germ; g isa Germ && g.z isa Real && _plain_state(g) isa Tuple{Vararg{Real}})
_real_germ(g::Germ) = Germ(real(g.z), map(real, g.state), map(real, g.error), g.sheet)

# What to try at a germ, in this order. Next to a single pole, or where the solution is almost
# rational, the last orders of a jet hold nothing but rounding, and a smaller pair has
# a larger disc.
_degrees(m) = (m,)
_continuation(m) = m
function _degrees(m::Continuation{<:PadeKernel})
    k = m.kernel
    lower = [PadeKernel((f * k.m) ÷ 5, (f * k.n) ÷ 5, k.tolerance) for f in (4, 3)]
    return [m; [Continuation(l) for l in lower if l.m >= 4 && l.n >= 4]]
end

function _nearest_disc(index, w)
    discs = index.discs
    ρ = float(first(discs).radius)
    while true
        ids = touching(index, Disc(w, ρ))
        if !isempty(ids)
            gap, k = findmin(k -> abs(discs[k].center - w) - float(discs[k].radius), ids)
            return gap, float(discs[ids[k]].radius)
        end
        ρ *= 2
    end
end
# A chart whose inherited error takes most of the read budget would only lead to smaller ones.
# Continuation is the wrong maker there (DESIGN.md §3).
_exhausted(A, c) = !(chordal_error_at(c, center(c)) <= A.tol * A.scale / 4)
# A chart that covers w, or else the charts that do not, the closest first. The first germ to try is
# the one nearest to w. This only reads the atlas, so that several tasks can do it at once.
const ATTEMPTS = 4 # for each clearance, times the effort
const SEPARATION = 1 / 20
const REACH = 0.85
# A chart that covers w but is smaller than its neighbours by this factor, or whose germ disc is, waits until no other
# germ nearby does better: spurious poles shrink a chart, and growth would creep on from it in ever smaller steps.
const SHRINK = 2.5
_useful_radius(c) = min(c.domain.radius, (d = _germ_disc(germ_domain(c)); isnothing(d) ? c.domain.radius : d.radius))
function _chart_towards(A, maker, makers, w, step, divisors, effort, axis, spent)
    nothing_near = Tuple{typeof(A.tol),Chart}[]
    a = _series_chart(maker, A, w, HANDOVER)
    isnothing(a) || return a, nothing_near, 1, false
    # More germs have the same inherited errors, so they do not help where those are too large.
    a, others, built, spent = spent && effort > 1 ? (nothing, nothing_near, 0, true) :
                              _continued_towards(A, makers, w, step, divisors, effort, axis)
    # Series discs shrink to nothing at the edge of their region, so wait until no germ helps.
    isnothing(a) && effort > 1 || return a, others, built, spent
    a = _series_chart(maker, A, w, HANDOVER / 8)
    return a, others, built + !isnothing(a), spent
end
# The approximant of a jet whose last orders hold only rounding can have a spurious pole close to the germ. Then the
# germ disc ends there, far short of what the tolerances allow, and the chart leads nowhere, however well it reads.
function _leads_on(A, m, c)
    d = _germ_disc(germ_domain(c))
    isnothing(d) && return true
    expected = (Float64(A.germ_tol) / Float64(A.tol))^(1 / (_jet_order(m) + 1))
    return d.radius >= expected / 4 * c.domain.radius
end
# The chart whose germs are the closest to w, if they are so by a part of its size
function _closer_germs(A, w, others)
    gap(c) = (d = _germ_disc(germ_domain(c)); isnothing(d) ? Inf : Float64(abs(d.center - w) - d.radius))
    isempty(others) && return nothing
    g, k = findmin(x -> gap(last(x)), others)
    a = last(others[k])
    near = touching(A.index, Disc(w, oftype(float(a.domain.radius), 2abs(center(a) - w))))
    return g < minimum(k -> gap(A[A.ids[k]]), near; init=Inf) - a.domain.radius / 20 ? k : nothing
end
function _continued_towards(A, makers, w, step, divisors, effort, axis)
    T = numbertype_of(eltype(A.index.discs))
    first_gap, first_radius = _nearest_disc(A.index, w)
    within(ρ) = filter!(k -> _from_germ(A[A.ids[k]]), touching(A.index, Disc(w, ρ)))
    # The nearest disc may come from a series, which has no germs here.
    from = within(max(first_gap, zero(T)) + first_radius / 2)
    isempty(from) && return nothing, Tuple{T,Chart}[], 0, false
    gap, radius = minimum(k -> (abs(A.index.discs[k].center - w) - T(A.index.discs[k].radius), T(A.index.discs[k].radius)), from)
    near(ρ) = within(max(gap, zero(T)) + ρ)
    # Measure clearance by the largest disc nearby. Measured by a small chart next to a pole or a
    # divisor it would admit a smaller one still closer, and so on.
    R = maximum(k -> T(A.index.discs[k].radius), near(radius / 2))
    ids = near(R / 2)
    R = maximum(k -> T(A.index.discs[k].radius), ids)
    # Towards a cusp discs shrink with the distance to it, and the largest one nearby asks for more room than there is. So give way where growth is stuck.
    clear = R / T(sqrt(effort))
    # A germ next to an old one gives the same chart again.
    used = [Complex{T}(A.index.discs[k].center) for k in ids]
    others, built, spent = Tuple{T,Chart}[], 0, 0
    # A chart is about as large as its neighbours. From farther away the clearest germ does not reach w, so those wait.
    # (On the real axis the next germ may have to lie far off, between two poles.)
    near_by = T(REACH) * radius
    reads = nothing # the largest chart that covers w, but is so small that growth would creep on from it
    for within in (axis ? ((zero(T), T(Inf)),) : ((zero(T), near_by), (near_by, T(Inf))))
        places = Tuple{Int,T,Complex{T},Int}[]
        for k in ids
            _germs_towards!(places, A, A.ids[k], w, step, divisors, clear, effort > 1 || axis, axis ? AXIS_GRID : effort > 1 ? WHOLE_GRID : GERM_GRID, within)
        end
        sort!(places; by=x -> (x[1], x[2]))
        tried = zeros(Int, length(CLEARANCES))
        for (level, _, z, i) in places
            tried[level] < ATTEMPTS * effort && all(x -> effort * abs(x - z) > R * SEPARATION, used) || continue
            tried[level] += 1
            push!(used, z)
            j, h = _parent(A, i, z)
            g = axis ? _real_germ(h) : h
            for (m, ws) in makers
                built += 1
                a = try
                    _child(m, A, g, j, ws)
                catch e
                    e isa Union{KernelFailure,UnboundedTail,JetOverflow,SingularGerm} || rethrow()
                    continue
                end
                _exhausted(A, a) && (spent += 1; break)
                a.domain isa Disc || throw(ArgumentError("Growth over a region needs discs from the maker."))
                if w in a.domain
                    a.domain.radius >= R / SHRINK && _leads_on(A, m, a) && return a, others, built, false
                    (isnothing(reads) || _useful_radius(a) > _useful_radius(reads)) && (reads = a)
                else
                    push!(others, (T(abs(center(a) - w) - a.domain.radius), a))
                end
            end
        end
        isnothing(reads) || return reads, others, built, false
    end
    return nothing, sort!(others; by=first), built, spent > 0 && isempty(others)
end

"""
    cover!(A, target; maxcharts=10000, step=0.95, maker=A.maker, round=1024, tasks=Threads.nthreads())

Extend the atlas until its discs cover the target. The exact cover names exposed points, the
nearest germ of the existing charts is taken for each (at most the fraction `step` of the germ
disc from the centre of its chart, and clear of poles), and a chart is built there. It enters
the atlas only if it covers the point, or at least a new part of the target or of a
connecting path. Returns a [`GrowthReport`](@ref). Use a number, a vector of
numbers or a closed [`Domain`](@ref) as target. `maxcharts` limits new charts.

Growth goes in rounds. A round builds charts at up to `round` exposed points that lie apart from each
other, in `tasks` tasks, and enters them in a fixed order. The atlas depends on `round` but
not on `tasks` or the number of threads. A right-hand side has to allow calls from several
tasks at once, or use `tasks=1`.
"""
function cover!(A::Atlas, target; maxcharts::Integer=10000, step=0.95, maker=A.maker, round::Integer=1024,
                tasks::Integer=Threads.nthreads())
    isempty(A) && throw(ArgumentError("Supply a seed chart before growing an atlas."))
    0 < step < 1 && maxcharts >= 0 ||
        throw(ArgumentError("Use 0 < step < 1 and nonnegative maxcharts."))
    min(round, tasks) >= 1 || throw(ArgumentError("Use at least one point per round and one task."))
    T = numbertype_of(eltype(A.index.discs))
    region = _target(T, target)
    target_cover = _disc_cover(A, region)
    iscovered(target_cover) && return GrowthReport(true, 0, 0, :covered)
    isnothing(maker) && throw(ArgumentError("Supply a maker to extend this atlas."))
    connected = _connect(A, region)
    cover = connected === region ? target_cover : _disc_cover(A, connected)
    axis = _real_seed(A) && _on_axis(connected)
    workspaces = [[(m, _growth_workspace(m, A, axis ? T : Complex{T})) for m in _degrees(_continuation(maker))] for _ in 1:min(tasks, round)]
    divisors = _divisors(A.problem)
    blocked, spent = Set{Vertex}(), Set{Vertex}()
    frontier = Frontier()
    refill!() = for (k, i) in enumerate(A.ids)
        push!(frontier, (_priority(A, A[i]), k))
    end
    refill!()
    small(k) = k > length(A.ids) || _from_germ(A[A.ids[k]])
    added, built, since, effort = 0, 0, 0, 1
    function enter!(a)
        glue!(A, a; check=false)
        push!(cover, a.domain)
        push!(frontier, (_priority(A, a), length(cover.heads)))
        cover === target_cover || push!(target_cover, a.domain)
        added += 1
    end
    while added < maxcharts && !iscovered(target_cover)
        vs = _round(cover, frontier, blocked, min(round, maxcharts - added), small)
        if isempty(vs)
            # Charts that came later may reach what no germ reached before.
            # Otherwise try more germs at the points that are left.
            isempty(blocked) && break
            added == since && (effort *= 4)
            effort <= 16 || break
            empty!(blocked)
            since = added
            refill!()
            continue
        end
        old, before = length(cover.heads), added
        results = _in_tasks(vs, workspaces) do v, makers
            w = _location(cover, v)
            w, _chart_towards(A, maker, makers, w, T(step), divisors, effort, axis, v in spent)...
        end
        for (v, (w, a, others, n, used_up)) in zip(vs, results)
            built += n
            used_up ? push!(spent, v) : delete!(spent, v)
            # An earlier chart of the round may have covered the point.
            any(>(old), containing(cover.index, w)) && continue
            if isnothing(a)
                k = findfirst(x -> extends(cover, last(x).domain), others)
                # A chart reads farther than its germs reach. Next to a singular value of the equation the charts at the end of a large one
                # are smaller and lie within it, and only their germs lead on.
                isnothing(k) && effort > 1 && (k = _closer_germs(A, w, others))
                isnothing(k) ? push!(blocked, v) : enter!(last(others[k]))
            else
                extends(cover, a.domain) ? enter!(a) : push!(blocked, v)
            end
        end
        # Growth that moves again goes on in large steps. Germs that are taken close to everything give small charts, which ask for more of them.
        if effort > 1 && added > before
            effort, since = 1, added
            empty!(blocked)
            refill!()
        end
    end
    done = iscovered(target_cover)
    return GrowthReport(done, added, built - added, done ? :covered : added == maxcharts ? :limit : isempty(spent) ? :stalled : :exhausted)
end
