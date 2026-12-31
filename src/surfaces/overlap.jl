# Replay one lineage to a point on the overlap. The original germ and all
# intermediate centres are retained, but all subsequent jets are recomputed
# at a different order with a smaller local tolerance.
function _refined_germ(A, i, z)
    m = A[i].provenance.maker
    path = [z]
    while true
        c = A[i]
        push!(path, center(c))
        j = c.provenance.parent
        iszero(j) && break
        0 < j < i && center(c) in A[j] || throw(ArgumentError("Broken chart lineage."))
        i = j
    end
    g = A[i].germ
    p = liftpath(A.problem, reverse!(path), g.state;
                 punctures=m.plane, order=m.order + max(8, m.order ÷ 3),
                 maxstep=m.maxstep, tol=A.tol/16, sheet=g.sheet, error=g.error)
    return p.state, error_at(p.atlas[end], z)
end

"""
    overlap_status(A, i, j; refine=true)

Diagnose a sampled overlap in an atlas from [`liftpath`](@ref). Return
`:disjoint` or `:match` if no violation is observed. A violation on
homotopic lineages is `:error`, assuming the deleted points contain all
branch points. Distinct words alone do not imply distinct sheets. With
`refine=true` recompute both germs from the seed at higher order, returning
`:different_sheet` only if both agree with their refined reads while the
two refined reads remain separated. Otherwise return `:error` for a failed
profile or `:unresolved` when the evidence is insufficient. This numerical
check is not a validated bound.
"""
function overlap_status(A::Atlas, i::Integer, j::Integer; refine=true)
    a, b = A[i], A[j]
    z = _witness(a, b)
    isnothing(z) && return :disjoint
    d = _defect(a, b, i, j, z)
    d.matches && return :match
    _same_sheet(a, b, z) && return :error
    refine && a isa LiftChart && b isa LiftChart || return :unresolved
    u, e = _refined_germ(A, i, z)
    v, f = _refined_germ(A, j, z)
    maximum(abs, map(-, u, _lift_state(a, z))) <= e + error_at(a, z) || return :error
    maximum(abs, map(-, v, _lift_state(b, z))) <= f + error_at(b, z) || return :error
    return maximum(abs, map(-, u, v)) > e + f ? :different_sheet : :unresolved
end

# A disc that excludes a lies in a half-plane through a. Of its infinitely
# many exponential preimages only one belongs to this lift.
struct LogStrip{T}
    ordinate::T
end
Base.in(z::Number, s::LogStrip{T}) where {T} = abs(imag(z) - s.ordinate) < T(π)/2

"""
    pullback(inv(LogCoordinate(a, k)), lift::LiftedPath)

Unwrap a lift along `z = a + exp(ζ)`, starting on logarithm branch `k`.
Each chart keeps only the component of its exponential preimage joined
to the preceding one. The result is a readable atlas in the ζ-plane.
"""
function pullback(φ::Inverse{<:LogCoordinate}, p::LiftedPath)
    A, L = p.atlas, φ.coordinate
    T = typeof(A.tol)
    B = Atlas(; tol=A.tol, germ_tol=A.germ_tol, scale=A.scale, T)
    ζ = L(first(p.path))
    z = first(p.path)
    for i in p.walk
        c = A[i]
        a = center(c)
        c.domain isa Disc && abs(a - L.a) >= c.domain.radius ||
            throw(ArgumentError("A log lift needs disc charts excluding the branch point."))
        # For a replayed walk, consecutive centres need not lie inside
        # each other's discs. Their angular separation is still below π.
        ζ += log((a - L.a) / (z - L.a))
        k = round(Int, (imag(ζ) - angle(a - L.a)) / (2T(π)))
        ψ = inv(LogCoordinate(L.a, k))
        q = restrict(pullback(ψ, c), LogStrip(imag(ζ)))
        glue!(B, q; check=false)
        z = a
    end
    return B
end
