struct Feature{S}
    location::Complex{S}
    multiplicity::Int
    leading::Complex{S}
    residue::Complex{S}
    error::S
    small_residue::Bool
    near_zero::Bool
    unresolved::Bool
end
function Base.getproperty(p::Feature, k::Symbol)
    k === :spurious && return p.small_residue || p.near_zero
    return getfield(p, k)
end
Base.propertynames(p::Feature, private::Bool = false) = (fieldnames(typeof(p))..., :spurious)
struct _Root{S}
    z::Complex{S}
    count::Int
    error::S
    unresolved::Bool
end
function _polyderivative(p)
    return [p[j + 1] * j for j in 1:(length(p) - 1)]
end

# Slopes of the upper Newton polygon give starting radii. Each edge has
# exactly its horizontal length in seeds, with staggered angles to break
# conjugation symmetry at a pair of real roots.
function _seeds(p::Vector{Complex{S}}) where {S}
    hull = Int[]
    y = log.(abs.(p))
    for j in eachindex(p)
        iszero(p[j]) && continue
        while length(hull) >= 2
            i, l = hull[end], hull[end - 1]
            (y[i] - y[l]) * (j - i) > (y[j] - y[i]) * (i - l) && break
            pop!(hull)
        end
        push!(hull, j)
    end
    roots = Complex{S}[]
    for k in 2:length(hull)
        i, j = hull[k - 1], hull[k]
        d = j - i
        r = exp((y[i] - y[j]) / d)
        θ = angle(-p[i] / p[j])
        for l in 0:(d - 1)
            push!(roots, r * cis((θ + 2S(π) * (l + inv(S(k + 1)))) / d))
        end
    end
    return roots
end

function _aberth!(roots, p, tol)
    S = typeof(real(p[1]))
    for _ in 1:(precision(S) + length(p))
        done = true
        for i in eachindex(roots)
            z = roots[i]
            v, dv = _horner(p, length(p) - 1, z, Val(2))
            iszero(v) && continue
            s = zero(z)
            for j in eachindex(roots)
                (i == j || z == roots[j]) && continue
                s += inv(z - roots[j])
            end
            d = dv - v * s
            iszero(d) && continue
            step = v / d
            if abs(step) > tol.refine * abs(z)
                roots[i] = _finite(z - step)
                done = false
            end
        end
        done && break
    end
    return roots
end

# Solve D^(l-1) p = 0 for an l-fold cluster. The derivative here has a
# simple zero, whereas a single root of the original polynomial can move
# by the l-th root of its coefficient perturbation.
function _polish(p, z, l, spread, tol)
    q = p
    for _ in 2:l
        q = _polyderivative(q)
    end
    for _ in 1:precision(typeof(real(z)))
        f, d = _horner(q, length(q) - 1, z, Val(2))
        iszero(d) && break
        step = f / d
        abs(step) <= tol.refine * abs(z) && break
        z = _finite(z - step)
    end
    f, d = _horner(q, length(q) - 1, z, Val(2))
    bound = first(_majorants(q, length(q) - 1, z, Val(1)))
    err = iszero(d) ? abs(z) + spread : (abs(f) + tol.refine * bound) / abs(d)
    if l > 1 && !iszero(z)
        err += spread^2 / abs(z)
    end
    v = abs(evalpoly(z, p))
    norm = first(_majorants(p, length(p) - 1, z, Val(1)))
    bad = iszero(d) || iszero(z) || v > norm * max(length(p) * tol.refine, (spread / abs(z))^l * length(p))
    return _Root(z, l, err, bad)
end

# The splitting scale grows as ε^(1/l). Proximity only proposes a
# cluster. Every lower derivative must nearly vanish at the polished
# centre, relative to its own absolute Horner majorant.
function _group(p, roots, indices, tol, cluster)
    S = typeof(real(first(roots)))
    seed = roots[first(indices)]
    if !iszero(cluster)
        for l in length(indices):-1:2
            spread = abs(roots[indices[l]] - seed)
            spread * sqrt(S(l)) <= abs(seed) || continue
            # The search radius must include candidates at the backward
            # error allowed below. For (x-z)^l the majorant at z is
            # (2|z|)^l, and the distance between two roots spans a diameter.
            backward = length(p)^2 * tol.refine
            relative = max(cluster, 4 * backward^(one(S) / l))
            spread <= relative * abs(seed) || continue
            mean = sum(i -> roots[indices[i]], 1:l) / l
            r = _polish(p, mean, l, spread, tol)
            (r.unresolved || abs(r.z - mean) > spread + tol.refine * abs(seed)) && continue
            q = p
            valid = true
            for k in 1:l
                bound = first(_majorants(q, length(q) - 1, r.z, Val(1)))
                allowance = backward
                # A Darboux-supported double pole may split from truncation
                # even if the arithmetic is exact.
                if l == 2 && k == 1 && cluster > tol.cluster
                    allowance = max(allowance, cluster^2)
                end
                if abs(evalpoly(r.z, q)) > bound * allowance
                    valid = false
                    break
                end
                q = _polyderivative(q)
            end
            valid && return r
        end
    end
    return _polish(p, seed, 1, zero(S), tol)
end

function _roots(v, tol, cluster = tol.cluster)
    S = _measuretype(eltype(v))
    result = _Root{S}[]
    n = _previous(v, length(v) - 1)
    n < 0 && throw(KernelFailure("Every point is a zero. Use a nonzero model for isolated roots."))
    d = 0
    while d < n && iszero(v[d + 1])
        d += 1
    end
    d > 0 && push!(result, _Root(zero(Complex{S}), d, zero(S), false))
    n == d && return result
    b = _balance(v, n)
    p = Complex{S}[_weight(float(v[i + 1]), b * (i - d)) for i in d:n]
    all(isfinite, p) || throw(KernelFailure("Root scaling overflow. Increase precision."))
    roots = _aberth!(_seeds(p), p, tol)
    used = falses(length(roots))
    for i in eachindex(roots)
        used[i] && continue
        indices = sort!([j for j in i:length(roots) if !used[j]], by = j -> abs(roots[j] - roots[i]))
        r = _group(p, roots, indices, tol, cluster)
        for l in 1:r.count
            used[indices[l]] = true
        end
        push!(result, _Root(_binary(r.z, b), r.count, ldexp(r.error, b), r.unresolved))
    end
    return sort!(result, by = r -> abs(r.z))
end

function _numerator(a::Model)
    return a.p[1:(a.m + 1)]
end
# Cleared numerator of D^l log q. Differentiating p/q^l once gives
# (p' q - l p q')/q^(l+1).
function _polymul(p, q)
    s = zeros(eltype(p), length(p) + length(q) - 1)
    for i in eachindex(p),j in eachindex(q)
        s[i + j - 1] += p[i] * q[j]
    end
    return s
end
function _numerator(a::Model{<:TauKernel{<:LogDensity{J}}}) where {J}
    d = a.kernel.density
    q = a.q[1:(a.n + 1)]
    E = eltype(q)[d.entire...]
    a.n == 0 && return E
    dq = _polyderivative(q)
    p = dq
    for l in 1:(J - 1)
        p = _polymul(_polyderivative(p), q) - l * _polymul(p, dq)
        E = _polymul(E, q)
    end
    E = _polymul(E, q)
    p .*= convert(eltype(q), d.weight)
    for _ in 1:J
        p ./= a.scale
    end
    for i in eachindex(p)
        E[i] += p[i]
    end
    return E
end
function _numerator(a::Model{<:TauKernel})
    a.n == 0 && return [zero(eltype(a.q))]
    q = a.q[1:(a.n + 1)]
    d = _polyderivative(q)
    a.kernel.density isa SimplePole && return d
    dd = _polyderivative(d)
    p = zeros(eltype(q), 2a.n - 1)
    for i in eachindex(d),j in eachindex(d)
        p[i + j - 1] += d[i] * d[j]
    end
    for i in eachindex(q),j in eachindex(dd)
        p[i + j - 1] -= q[i] * dd[j]
    end
    return p
end
singularities(a::ClosedForm) = a.poles
functionzeros(a::ClosedForm) = a.roots
singularities(a::Model{TaylorKernel}) = Feature{_measuretype(eltype(a.p))}[]

function _poles(a, tol)
    cluster = tol.cluster
    if a.kernel isa PadeKernel
        # A double pole supported by the jet may be split by truncation,
        # even at arbitrarily high working precision.
        r = radius(a)
        if r isa RadiusEstimate && r.kind == Pole && round(r.exponent) == -2
            cluster = max(cluster, inv(typeof(cluster)(a.order)^2))
        end
    end
    return _roots(a.q[1:(a.n + 1)], tol, cluster)
end

function _feature(a, r, l, lead, res, small, close)
    S = typeof(r.error)
    return Feature{S}(a.centre + a.scale * r.z, l, lead, res, r.error * a.scale, small, close, r.unresolved)
end
function singularities(a::Model{<:TauKernel})
    tol = _settings(a.kernel, eltype(a.q))
    d = a.kernel.density
    return map(_poles(a, tol)) do r
        l = _height(d)
        lead = _logweight(d) * r.count
        for i in 1:(l - 1)
            lead *= -i
        end
        _feature(a, r, l, lead, l == 1 ? lead : zero(lead), false, false)
    end
end
# The residue of a multiple pole is the (l-1)st divided derivative of
# p divided by the deflated denominator.
function _laurent(p, q, z, l)
    for _ in 1:l
        t = similar(q, length(q) - 1)
        t[end] = q[end]
        for j in (length(t) - 1):-1:1
            t[j] = q[j + 1] + z * t[j + 1]
        end
        q = t
    end
    h = _divide(_horner(p, length(p) - 1, z, Val(l)), _horner(q, length(q) - 1, z, Val(l)), Val(l))
    return first(h), last(h)
end
function singularities(a::Model{<:PadeKernel})
    tol = _settings(a.kernel, eltype(a.q))
    p = complex.(float.(_numerator(a)))
    q = complex.(float.(a.q[1:(a.n + 1)]))
    S = _measuretype(eltype(a.p))
    results = Feature{S}[]
    a.n == 0 && return results
    zeros = all(iszero, p) ? _Root{S}[] : _roots(p, tol)
    for r in _poles(a, tol)
        lead, res = _laurent(p, q, r.z, r.count)
        scale = maximum(i -> abs(float(a.data[i + 1])) * abs(r.z)^i, 0:min(a.order, 2))
        small = abs(lead) <= tol.residue * scale * abs(r.z)^r.count
        close = any(x -> abs(x.z - r.z) <= tol.distance * abs(r.z), zeros)
        push!(results, _feature(a, r, r.count, lead * a.scale^r.count, res * a.scale, small, close))
    end
    return results
end
function functionzeros(a::Model)
    tol = _settings(a.kernel, eltype(a.q))
    roots = _roots(_numerator(a), tol)
    if a.kernel isa TauKernel
        poles = _poles(a, tol)
        filter!(r -> !any(s -> s.count > 1 && abs(s.z - r.z) <= tol.cluster * abs(s.z), poles), roots)
    end
    return [_feature(a, r, r.count, zero(r.z), zero(r.z), false, false) for r in roots]
end
