# On one segment each disc cuts out a single open parameter interval.
# At its forward end, take a matching neighbour extending the interval
# furthest. Every handover then has an open common neighbourhood.
function _line_interval(d::Disc, z, w)
    v = (d.center - z) / w
    h² = (float(d.radius) / abs(w))^2 - imag(v)^2
    h² > 0 || return nothing
    h = sqrt(h²)
    return real(v) - h, real(v) + h
end

function liftpath(A::Atlas, path; start::Integer=1)
    zs = collect(_path_vertices(path))
    isempty(zs) && throw(ArgumentError("Supply the starting vertex."))
    a = A[start]
    first(zs) in a || throw(NotCoveredError(first(zs)))
    all(c -> c.domain isa Disc, A) || throw(ArgumentError("Replaying paths needs disc charts."))
    word = a isa LiftChart ? _word_at(a, first(zs)) * sheetword(a.provenance.maker.plane, zs) : SheetWord()
    edges = [Int[] for _ in 1:length(A)]
    for (i,j) in nerve(A)
        push!(edges[i], j)
        push!(edges[j], i)
    end
    walk = [Int(start)]
    for k in 2:length(zs)
        z, target = zs[k-1], zs[k]
        w = target - z
        iszero(w) && continue
        while !(target in A[last(walk)])
            i = last(walk)
            current = _line_interval(A[i].domain, z, w)
            isnothing(current) && throw(NotCoveredError(z))
            t = best = last(current)
            next = i
            for j in edges[i]
                interval = _line_interval(A[j].domain, z, w)
                isnothing(interval) && continue
                left, right = interval
                if left < t && best < right
                    best, next = right, j
                end
            end
            next != i || throw(NotCoveredError(z + t*w))
            push!(walk, next)
        end
    end
    c = A[last(walk)]
    u = isnothing(A.problem) ? Tuple(entries(c(last(zs)))) : state(A.problem, c, last(zs))
    return LiftedPath(A, zs, walk, u, word)
end

function _closed_vertices(loop)
    zs = _path_vertices(loop)
    !isempty(zs) && first(zs) == last(zs) || throw(ArgumentError("Monodromy requires a closed path."))
    return zs
end

"""
    monodromy_action(eq, loop; kwargs...)

The (possibly nonlinear) return map on germ states. Each invocation lifts
the loop anew. Use [`liftpath`](@ref) directly to keep the atlas.
"""
function monodromy_action(eq::Problem, loop; kwargs...)
    zs = _closed_vertices(loop)
    return u -> liftpath(eq, zs, u; kwargs...).state
end

"""
    monodromy_matrix(eq, loop; report=false, kwargs...)

For a **homogeneous linear** system or scalar equation, the matrix acting
on column states at the base point. The j-th column is the lift of the j-th
unit germ, read back through the nerve. Following A then B acts by M_B M_A.
With `report=true` also return the lifts and their replayed walks.
"""
function monodromy_matrix(eq::Problem{N,D}, loop; report=false, kwargs...) where {N,D}
    zs = _closed_vertices(loop)
    d = max(N, D)
    lifts = [liftpath(eq, zs, ntuple(k -> Int(k == j), d); kwargs...) for j in 1:d]
    replays = [liftpath(p.atlas, zs) for p in lifts]
    matrix = [replays[j].state[i] for i in 1:d, j in 1:d]
    return report ? (; matrix, lifts, replays) : matrix
end
