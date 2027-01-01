"""A proposed gluing failed at a sampled point on the overlap."""
struct GlueMismatch{D} <: Exception
    defect::D
end
Base.showerror(io::IO, e::GlueMismatch) = print(io, "Charts disagree at ", e.defect.z,
    " by ", e.defect.defect, " (estimated error ", e.defect.error, ").")

function _neighbours(A, c)
    c.domain isa Disc || return eachindex(A.charts)
    ids = [A.ids[k] for k in touching(A.index, c.domain)]
    return inorder!(append!(ids, A.other))
end

# The point at equal depth on the line of centres lies in both open
# discs whenever they meet. Custom domains can supply their own witnesses.
function _witness(a, b)
    if a.domain isa Disc && b.domain isa Disc
        x, y = a.domain, b.domain
        r, s = float(x.radius), float(y.radius)
        z = x.center + (y.center - x.center) * (r / (r + s))
        return z in a && z in b ? z : nothing
    end
    for c in (a, b)
        z = try
            center(c)
        catch e
            e isa CoordinateSingularity || rethrow()
            continue
        end
        z in a && z in b && return z
    end
    return nothing
end
# The metric is chordal as soon as one of the charts is a map to the sphere.
_common_scale(a, b) = min(value_scale(a), value_scale(b))
_distance(a, b, z, s) = isinf(s) ? _absmax(a(z) - b(z)) :
    maximum(map((u, v) -> chordal(u, v, s), _components(homogeneous(a, z)), _components(homogeneous(b, z))))
function _defect(a, b, i, j, z)
    s = _common_scale(a, b)
    d = _distance(a, b, z, s)
    e = isinf(s) ? error_at(a, z) + error_at(b, z) : chordal_error_at(a, z, s) + chordal_error_at(b, z, s)
    return (; i, j, z, defect=d, error=e, matches=d <= e)
end
_same_sheet(a, b, z) = a.sheet == b.sheet
function _check_glue(A, c)
    for i in _neighbours(A, c)
        a = A[i]
        z = _witness(a, c)
        isnothing(z) && continue
        _same_sheet(a, c, z) || continue
        d = _defect(a, c, i, length(A)+1, z)
        d.matches || throw(GlueMismatch(d))
    end
end

"""
    defects(A; tasks=Threads.nthreads())

Sample overlapping charts. Each entry gives chart numbers `i,j`, a witness
`z`, the `defect`, the summed `error` and `matches`. The defect is absolute between
holomorphic charts and [`chordal`](@ref) at the value scale otherwise. Sampling is a
diagnostic, not a proof of equality throughout a component.
"""
function defects(A::Atlas; tasks::Integer=Threads.nthreads())
    found = _in_tasks(eachindex(A.charts), 1:tasks; chunk=16) do j, _
        b, out = A[j], NamedTuple[]
        for i in _neighbours(A, b)
            i < j || continue
            a = A[i]
            z = _witness(a, b)
            isnothing(z) || push!(out, _defect(a, b, i, j, z))
        end
        out
    end
    return reduce(append!, found; init=NamedTuple[])
end

"""The edges `(i,j)` of the glue graph, one per sampled matching overlap."""
nerve(A::Atlas) = [(d.i, d.j) for d in defects(A) if d.matches]

"""
    compare(A, B, z; sheet=nothing)
    compare(A, B)

Defect of the two owned reads at z, or a vector of comparisons
at chart-overlap witnesses on their common support. The metric is that of
[`defects`](@ref).
"""
function compare(A::Atlas, B::Atlas, z::Number; sheet=nothing)
    a, b = A[owner(A, z; sheet)], B[owner(B, z; sheet)]
    return _distance(a, b, z, _common_scale(a, b))
end
function compare(A::Atlas, B::Atlas)
    out = NamedTuple[]
    for b in B, k in _neighbours(A, b)
        a = A[k]
        z = _witness(a, b)
        isnothing(z) && continue
        _same_sheet(a, b, z) || continue
        i, j = owner(A, z; sheet=_sheet_at(a, z)), owner(B, z; sheet=_sheet_at(b, z))
        push!(out, _defect(A[i], B[j], i, j, z))
    end
    return out
end

"""
    poles(A; sheet=nothing, tasks=Threads.nthreads())

The poles that the charts of the atlas contain and trust, each reported once, by the chart
in which it lies least deep. Returns features with physical locations and
multiplicities. The `error` of a location includes the error the chart inherited.
See [`pole_radius`](@ref) for the disc in which absolute reads fail.
"""
poles(A::Atlas; sheet=nothing, tasks::Integer=Threads.nthreads()) = _features(_charted_poles, A, sheet, tasks)
"""
    zeros(A; value=0, sheet=nothing, tasks=Threads.nthreads())

The zeros of the solution in the charts of the atlas, or the points where it has another `value`, each reported once like the
[`poles`](@ref), with its `multiplicity`, the `error` of its `location` and the `leading` coefficient `c` of `u - value ~ c (z - location)^multiplicity`.

    A = pi_tritronquee()
    cover!(A, Box(-5.0, 5.0, -5.0, 5.0))
    zeros(A), zeros(A; value = 1 + 2im)
"""
Base.zeros(A::Atlas; value::Number=0, sheet=nothing, tasks::Integer=Threads.nthreads()) =
    _features(c -> _charted_zeros(c, value), A, sheet, tasks)
function _features(charted, A, sheet, tasks)
    charts = eachindex(A.charts)
    seen = convert(Vector{Vector{Feature}}, _in_tasks(charts, 1:tasks; chunk=4) do i, _
        c = A[i]
        isnothing(sheet) || c.sheet == sheet ? _contained(charted(c), c) : Feature[]
    end)
    kept = _in_tasks(charts, 1:tasks; chunk=64) do i, _
        c = A[i]
        filter(p -> !_reported_elsewhere(A, seen, p, c, (depth(c, p.location), i)), seen[i])
    end
    return reduce(append!, kept; init=Feature[])
end
function _contained(features, c)
    out = Feature[]
    for p in features
        p isa Feature && _trusted(p) && p.location in c && push!(out, p)
    end
    return out
end
# The own and the inherited errors of a Padé chart of one function, its precise pair and its radius on the jet scale
function _pair_parts(c::PairChart)
    ps, d = _sphere_profiles(_unscaled(c.profile)), c.germ_domain
    return all(p -> p.model isa Model{<:PadeKernel}, ps) ? zip(ps, d.profiles, d.models, map(b -> abs(c.coordinate.scale) / b.scale, d.models)) : nothing
end
# A chart that is good for reads only has the pair of its reads
function _pair_parts(c::Chart{<:Affine,<:Model{<:PadeKernel},<:ErrorProfile,<:Any,<:Any,<:Any,<:Any,Nothing})
    p = c.profile.estimate isa RescaledEstimate ? _unscaled(c.profile) : nothing
    return p isa SphereProfile && p.model isa Model{<:PadeKernel} ? ((p, p, p.model, abs(c.coordinate.scale) / p.model.scale),) : nothing
end
_pair_parts(c) = nothing
function _charted_zeros(c, value)
    parts = _pair_parts(c)
    isnothing(parts) || return contained_zeros(only(parts)..., value)
    iszero(value) || throw(ArgumentError("A chart of type $(typeof(c).name.name) at $(center(c)) finds zeros only."))
    return functionzeros(c)
end
function _charted_poles(c)
    parts = _pair_parts(c)
    isnothing(parts) && return singularities(c)
    found = [contained_poles(x...) for x in parts]
    out = first(found)
    # The components of a system share their poles.
    for f in Iterators.drop(found, 1), q in f
        any(p -> abs(p.location - q.location) <= 10 * (p.error + q.error), out) || push!(out, q)
    end
    return out
end
# Two charts place a pole at slightly different points, so compare the depths at which
# each of them sees it.
function _reported_elsewhere(A, seen, p, c, rank)
    for j in containing(A, p.location)
        j == rank[2] && continue
        b = A[j]
        b.sheet == c.sheet || continue
        for q in seen[j]
            abs(p.location - q.location) <= 10 * (p.error + q.error) + 1e-6 * abs(b.coordinate.scale) || continue
            (depth(b, q.location), j) < rank && return true
        end
    end
    return false
end
"""
    pole_radius(A, p; tol=A.tol * A.scale)

Radius of the disc about a pole `p` of [`poles`](@ref) outside which the absolute error of the
reads of A meets `tol`, sampled in twelve directions. Inside, read the atlas on the sphere, with
[`homogeneous`](@ref). An error `δ` in the position of an `l`-fold pole makes the absolute error
`l δ/r^(l+1)` at distance `r`, so the radius falls slowly with the error.
"""
function pole_radius(A::Atlas, p; tol=A.tol * A.scale, sheet=nothing)
    z, R = p.location, abs(A[owner(A, p.location; sheet)].coordinate.scale)
    r = max(p.error, eps(R))
    fails(w) = (i = tryowner(A, w; sheet); !isnothing(i) && !(error_at(A[i], w) <= tol))
    while r < R && any(k -> fails(z + r * _unitroot(typeof(r), 2k)), 0:(RIM ÷ 2 - 1))
        r *= oftype(r, 1.05)
    end
    return r
end
