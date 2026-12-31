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
function _defect(a, b, i, j, z)
    d = _absmax(a(z) - b(z))
    e = error_at(a, z) + error_at(b, z)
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
    defects(A)

Sample overlapping charts. Each entry gives chart numbers `i,j`, a witness
`z`, the absolute `defect`, the summed `error` and `matches`. Sampling is a
diagnostic, not a proof of equality throughout a component.
"""
function defects(A::Atlas)
    out = NamedTuple[]
    for (j, b) in enumerate(A), i in _neighbours(A, b)
        i < j || continue
        a = A[i]
        z = _witness(a, b)
        isnothing(z) || push!(out, _defect(a, b, i, j, z))
    end
    return out
end

"""The edges `(i,j)` of the glue graph, one per sampled matching overlap."""
nerve(A::Atlas) = [(d.i, d.j) for d in defects(A) if d.matches]

"""
    compare(A, B, z; sheet=nothing)
    compare(A, B)

Absolute defect of the two owned reads at z, or a vector of comparisons
at chart-overlap witnesses on their common support.
"""
compare(A::Atlas, B::Atlas, z::Number; sheet=nothing) = _absmax(A(z; sheet) - B(z; sheet))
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
    poles(A; sheet=nothing)

Trusted singularities at which the reporting chart owns the point.
Returns features with physical locations and multiplicities.
"""
function poles(A::Atlas; sheet=nothing)
    out = Feature[]
    for (i, c) in enumerate(A)
        isnothing(sheet) || c.sheet == sheet || continue
        for p in singularities(c)
            p isa Feature && _trusted(p) || continue
            tryowner(A, p.location; sheet) == i && push!(out, p)
        end
    end
    return out
end
