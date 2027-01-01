export Atlas, glue!, restrict, pullback, compare, nerve, poles, defects, GlueMismatch, pole_radius

"""
    Atlas(problem, seed::Germ; tol=1e-10, germ_tol, kernel, order, maker)
    Atlas(problem, first::Chart; tol, germ_tol, maker=nothing)
    Atlas(problem=nothing; tol, germ_tol, maker=nothing, T=Float64)

An indexed family of sections. With a germ, construct the first chart by
[`makechart`](@ref). With no seed, add charts with [`glue!`](@ref).
`A(z)` reads the chart of least depth, breaking ties in insertion order.
`A(z; sheet=s)` limits the search to one sheet. `owner(A,z)` is a chart
number, so `A[owner(A,z)]` is the owning chart. Reads of a built atlas are
thread-safe. Do not mutate it during reads.

With a seed chart, `homogeneous=true` fixes the representation of the
charts to that of the seed for type-stable scalar reads. Leave it false
to allow mixing approximants, coordinates and state types.

`tol` and `germ_tol` are relative to `scale`, the value scale of the problem.
The default `germ_tol` of a seeded atlas with Padé charts is `tol/10^10`, since a lineage adds up the errors of its
germs, and the default kernel has the degree for which that costs little reach: `[18/18]` for `tol=1e-10`.
The default scale for continuation is the larger of one and the initial
value's magnitude. The two budgets passed to makers are absolute. Padé charts are
read on the Riemann sphere at this scale, so an atlas covers and owns poles:
see [`poles`](@ref), [`chordal_error_at`](@ref) and [`homogeneous`](@ref).
"""
mutable struct Atlas{P,M,C,T,D<:Disc,V}
    const problem::P
    const maker::M
    charts::V
    const index::DiscIndex{D}
    const ids::Vector{Int}       # disc number → chart number
    const other::Vector{Int}     # arbitrary domains and coordinates
    const tol::T
    const germ_tol::T
    const scale::T
end
function _emptyatlas(eq, m, ::Type{C}, ::Type{D}, tol, germ_tol, scale, homogeneous=false) where {C,D}
    t, g, s = promote(float(tol), float(germ_tol), float(scale))
    isfinite(t) && 0 <= g <= t && isfinite(s) && s > 0 ||
        throw(ArgumentError("Use finite 0 ≤ germ_tol ≤ tol and positive finite scale."))
    V = homogeneous ? Vector{C} : Union{Vector{C},Vector{Chart}}
    return Atlas{typeof(eq),typeof(m),C,typeof(t),D,V}(
        eq, m, C[], DiscIndex{D}(), Int[], Int[], t, g, s)
end
function Atlas(eq=nothing; maker=nothing, tol=1e-10, germ_tol=tol/100, scale=1, T=Float64)
    return _emptyatlas(eq, maker, Chart, Disc{T,T}, tol, germ_tol, scale)
end
_disctype(d::Disc) = typeof(d)
_disctype(d) = Disc{Float64,Float64}
function Atlas(eq, c::Chart; maker=nothing, tol=1e-10, germ_tol=tol/100, scale=1, homogeneous=false)
    A = _emptyatlas(eq, maker, typeof(c), _disctype(c.domain), tol, germ_tol, scale, homogeneous)
    return glue!(A, c; check=false)
end
Atlas(c::Chart; kwargs...) = Atlas(nothing, c; kwargs...)
_seedscale(eq, g) = 1
_seedscale(::ODE, g) = max(1, _narrow(abs(first(entries(g.state)))))
_seedscale(::System, g) = max(1, _narrow(_absmax(g.state)))
# A lineage adds up the errors of its germs, and neighbouring solutions diverge. With germs only a thousand times better than the
# reads, Painlevé I ran out of accuracy after 600 charts. Germs carry twice the digits of Float64, so 1e-20 is in reach there.
_germ_tol(::Nothing, tol) = tol / oftype(tol, 10)^10
# A given kernel gets germs in proportion to its order, and those without wide germs a thousandth.
_germ_tol(k::PadeKernel, tol) = tol / oftype(tol, 10)^min(10, (k.m + k.n) // 6)
_germ_tol(k, tol) = tol / 1000
# At 0.55 digits for each order a germ disc has more than a quarter of the radius of convergence.
_kernel_for(germ_tol) = (m = clamp(ceil(Int, -0.9 * Float64(log10(germ_tol))), 8, 200); PadeKernel(m, m))
function Atlas(eq, g::Germ; tol=1e-10, kernel=nothing, maker=nothing, germ_tol=_germ_tol(_kernel(kernel, maker), tol), kwargs...)
    return _seeded(eq, g, something(kernel, _kernel(kernel, maker), _kernel_for(germ_tol)), maker; tol, germ_tol, kwargs...)
end
_kernel(kernel, maker) = isnothing(kernel) ? (maker isa Continuation ? maker.kernel : maker) : kernel
function _seeded(eq, g, kernel, given; tol, germ_tol, scale=_seedscale(eq, g), order=_defaultorder(kernel),
               maker=something(given, Continuation(kernel; order)), homogeneous=false, kwargs...)
    build(m) = Atlas(eq, makechart(m, eq, g; tol=scale*tol, germ_tol=scale*germ_tol, _scale_option(m, scale)..., kwargs...);
                     maker, tol, germ_tol, scale, homogeneous)
    first_maker = _continuation(maker)
    A = build(first_maker)
    _leads_on(A, first_maker, only(A.charts)) && return A
    # A lower degree without the spurious pole that is close to the germ here
    for m in _degrees(first_maker)[2:end]
        B = try
            build(m)
        catch e
            e isa Union{KernelFailure,UnboundedTail,JetOverflow} || rethrow()
            continue
        end
        reach(A) = _germ_disc(germ_domain(only(A.charts))).radius
        reach(B) > reach(A) && (A = B)
    end
    return A
end
_scale_option(m, s) = (;)
_scale_option(m::Continuation, s) = (; value_scale=s)
Base.length(A::Atlas) = length(A.charts)
Base.getindex(A::Atlas, i::Integer) = A.charts[i]
Base.firstindex(A::Atlas) = 1
Base.lastindex(A::Atlas) = length(A)
Base.iterate(A::Atlas, args...) = iterate(A.charts, args...)
Base.show(io::IO, A::Atlas) = print(io, "Atlas(", length(A), " charts, tol = ", A.tol, ")")

# Use the index's fast owner only when its depth and the chart's agree.
_indexable(::Type, c) = false
function _indexable(::Type{D}, c::Chart{<:Affine}) where {D<:Disc}
    d, φ = c.domain, c.coordinate
    return d isa D && d.center == φ.center && d.radius == abs(φ.scale)
end

"""
    glue!(A, c; check=true)

Insert a chart and return A. On the same sheet test the overlap before
insertion, throwing [`GlueMismatch`](@ref) on disagreement. Different
sheets may lie over the same base point. Use `check=false` for a known
matching family, or to inspect a proposed family with [`defects`](@ref).
"""
function glue!(A::Atlas{P,M,C,T,D,V}, c::Chart; check=true) where {P,M,C,T,D,V}
    if V === Vector{C} && !(c isa C)
        throw(ArgumentError("Chart type differs from that of the homogeneous atlas."))
    end
    check && _check_glue(A, c)
    i = length(A) + 1
    if _indexable(D, c)
        push!(A.index, c.domain)
        push!(A.ids, i)
    else
        push!(A.other, i)
    end
    if !(c isa C) && !(A.charts isa Vector{Chart})
        A.charts = convert(Vector{Chart}, A.charts)
    end
    push!(A.charts, c)
    return A
end

function containing(A::Atlas, z::Number; sheet=nothing)
    ids = [A.ids[i] for i in containing(A.index, z)]
    append!(ids, (i for i in A.other if z in A[i]))
    isnothing(sheet) || filter!(i -> _sheet_at(A[i], z) == sheet, ids)
    return inorder!(ids)
end
function tryowner(A::Atlas, z::Number; sheet=nothing)
    if isnothing(sheet) && isempty(A.other)
        k = tryowner(A.index, z)
        return isnothing(k) ? nothing : @inbounds A.ids[k]
    end
    if isnothing(sheet)
        k = tryowner(A.index, z)
        best = isnothing(k) ? nothing : A.ids[k]
        for i in A.other
            z in A[i] || continue
            isnothing(best) && (best = i; continue)
            x, y = depth(A[i], z), depth(A[best], z)
            (x < y || x == y && i < best) && (best = i)
        end
        return best
    end
    ids = containing(A, z; sheet)
    return isempty(ids) ? nothing : argmin(i -> depth(A[i], z), ids)
end
function owner(A::Atlas, z::Number; sheet=nothing)
    i = tryowner(A, z; sheet)
    isnothing(i) && throw(NotCoveredError(z))
    return i
end
Base.in(z::Number, A::Atlas) = !isnothing(tryowner(A, z))
(A::Atlas)(z::Number; sheet=nothing) = A[owner(A, z; sheet)](z)

"""
    read(A, zs; sheet=nothing, tasks=Threads.nthreads())

The values `A(z)` at many points, computed in several tasks.
"""
function Base.read(A::Atlas, zs::AbstractArray{<:Number}; sheet=nothing, tasks::Integer=Threads.nthreads())
    isempty(zs) && return map(z -> A(z; sheet), zs)
    out = similar(zs, typeof(A(first(zs); sheet)))
    # The type of the charts is known once they are an argument.
    _read!(out, A, A.charts, vec(zs), sheet, tasks)
    return out
end
function _read!(out, A, charts, zs, sheet, tasks)
    index, ids = A.index, A.ids
    if isnothing(sheet) && isempty(A.other)
        _run_tasks((k, _) -> (@inbounds out[k] = charts[ids[owner(index, zs[k])]](zs[k]); nothing), length(zs), 1:tasks, 1024)
    else
        _run_tasks((k, _) -> (@inbounds out[k] = A(zs[k]; sheet); nothing), length(zs), 1:tasks, 1024)
    end
    return
end
derivatives(A::Atlas, z, d::Val; sheet=nothing) = derivatives(A[owner(A, z; sheet)], z, d)
error_at(A::Atlas, z; sheet=nothing) = error_at(A[owner(A, z; sheet)], z)
chordal_error_at(A::Atlas, z, s=A.scale; sheet=nothing) = chordal_error_at(A[owner(A, z; sheet)], z, s)
homogeneous(A::Atlas, z; sheet=nothing) = homogeneous(A[owner(A, z; sheet)], z)
germ_at(A::Atlas, z; sheet=nothing) = germ_at(A.problem, A[owner(A, z; sheet)], z)

include("tasks.jl")
include("agreement.jl")
include("calculus.jl")
