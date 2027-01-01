abstract type AbstractFeature{S} end
"""
    Feature

A pole or zero of the model: `location`, `multiplicity`, `error`, and for poles
the `leading` Laurent coefficient and the `residue`. Four flags qualify it.

- `extrapolated`: the feature lies beyond the read domain of the model. At one
  resolution length `ρ = r/(N+1)` before a pole at depth `r`, the error estimate
  exceeds the size of the pole there. At a zero it exceeds the size the function
  has at the distance `ρ`. The location is a hint only.
- `uncertain`: `error` does not bound the location. It exceeds `ρ`, or `ρ/10`
  for a simple Padé pole, or another root lies within four times `error`, or
  another Padé pole without a zero next to it within `2ρ`, or the order is
  unresolved, or the density is suspect.
- `small_residue`, `near_zero`: raw evidence of a spurious pole. `spurious`
  combines them with the evidence of the jet.

Without the first two flags, `error` contains the distance to the true pole or
zero under the factor-ten model of `errorprofile`.

```jldoctest; setup = :(using PadeTaylor)
julia> p = only(singularities(build(PadeKernel(1, 1), ones(3))));

julia> p.location, p.extrapolated, p.uncertain
(1.0 + 0.0im, false, false)
```
"""
struct Feature{S} <: AbstractFeature{S}
    location::Complex{S}
    multiplicity::Int
    leading::Complex{S}
    residue::Complex{S}
    error::S
    small_residue::Bool
    near_zero::Bool
    extrapolated::Bool
    uncertain::Bool
    supported::Bool
end
"""
    CutFeature

An alternating chain of poles and zeros on a ray with a putative branch point
at `location`, its `direction`, an `error` and the number of `members`. No pole
order is assigned to a cut. Poles which the model locates, those that are neither
`extrapolated` nor `uncertain`, are never members of a cut, so a row of
true poles is a cut at most beyond them. Such a cut is `extrapolated`: the
estimate shortly before it exceeds the value of the model, and the coefficients
of the jet do not show its distance.

The logarithm log(1-z) has a cut from 1:

```jldoctest; setup = :(using PadeTaylor)
julia> f = [0.; -1 ./ (1:30)];

julia> [(c isa CutFeature, c.extrapolated) for c in singularities(build(PadeKernel(15, 15), f)) if !c.spurious]
1-element Vector{Tuple{Bool, Bool}}:
 (1, 0)
```
"""
struct CutFeature{S} <: AbstractFeature{S}
    location::Complex{S}
    direction::Complex{S}
    error::S
    members::Int
    extrapolated::Bool
end
function Base.getproperty(c::CutFeature, s::Symbol)
    s === :spurious && return false
    s === :uncertain && return true
    s === :multiplicity && return 0
    return getfield(c, s)
end
function Base.getproperty(p::Feature, k::Symbol)
    k === :spurious && return !p.supported && (p.small_residue || p.near_zero)
    return getfield(p, k)
end
Base.propertynames(p::Feature, private::Bool = false) = (fieldnames(typeof(p))..., :spurious)
# Physical location and error.
function _place(a, z, err)
    S = typeof(err)
    x = a.scale * z
    return a.centre + x, err * a.scale + eps(S) * (abs(a.centre) + abs(x))
end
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
struct AlgebraicRoots end
# An error δu of the jet multiplies τ by exp(∬δu/w), with one integral at a simple
# pole. This is the first order of that for a relative error of all coefficients,
# in moduli and up to the degree of the model. Beyond the nearest pole it exceeds
# the rounding of the evaluation by far.
function _jet_shift(a, H, r)
    weight = inv(abs(_logweight(a.kernel.density)))
    for _ in 1:H
        weight *= a.scale * r
    end
    # The coefficient u_j meets those of q up to degree n-H-j.
    below = total = zero(r)
    for i in 0:(a.n - H)
        below += abs(float(a.q[i + 1])) * r^i
        j = a.n - H - i
        total += below * abs(float(a.data[j + 1])) * r^j / prod(l -> j + l, 1:H)
    end
    return total * weight
end
# A Padé difference c t^k/q² induces a perturbation c t^k/p of
# the denominator. The tau model needs the omitted term before the
# logarithmic derivatives. Add rounding in the absolute polynomial.
function _perturbation(a, z)
    e = a.profile
    r = abs(z)
    arithmetic = (a.order + 1) * e.roundoff * _normpoly(a.q, a.n, r)
    amplitude = e.tail * (r / e.h)^e.power
    if a.kernel isa PadeKernel
        v = abs(first(_horner(a.p, a.m, z, Val(1))))
        iszero(v) && return arithmetic
        amplitude /= v
    else
        H = _height(a.kernel.density)
        arithmetic += e.roundoff * _jet_shift(a, H, r)
        amplitude /= abs(_logweight(a.kernel.density))
        for i in 1:H
            amplitude *= a.scale * r / (e.power + i)
        end
        # A near-cancellation in either of the last two coefficients can
        # conceal a term large enough to move a zero. The order-two
        # Cauchy envelope fitted to a trailing window gives a second
        # scale, before the quotient is differentiated.
        if !iszero(e.tail)
            k = e.power + H
            for i in max(1, a.n - isqrt(a.n)):a.n
                sample = abs(float(a.q[i + 1])) * r^i
                amplitude = max(amplitude, sample^(oftype(r, k) / i) * (oftype(r, i) / k)^(oftype(r, k) / 2))
            end
        end
    end
    return arithmetic + amplitude
end

function _group(p, roots, indices, tol, cluster, model, b)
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
            # Within one angular resolution element test truncation as
            # well as pure polynomial rounding. Farther apart we demand
            # the much stronger coefficientwise backward test.
            candidate = !(model isa AlgebraicRoots) && spread * (model.order + 1) <= abs(seed)
            (candidate || spread <= relative * abs(seed)) || continue
            mean = sum(i -> roots[indices[i]], 1:l) / l
            r = _polish(p, mean, l, spread, tol)
            (r.unresolved || abs(r.z - mean) > spread + tol.refine * abs(seed)) && continue
            extra = zero(S)
            if candidate
                δ = _perturbation(model, _binary(r.z, b))
                # q(z+h) ≈ D^l q(z) h^l/l!. Distinguish a split root
                # from resolvable curvature using the predicted diameter.
                coeff = abs(last(_horner(p, length(p) - 1, r.z, Val(l + 1))))
                if isfinite(δ) && !iszero(coeff) && spread <= 2 * (δ / coeff)^(one(S) / l)
                    extra = δ
                end
            end
            q = p
            valid = true
            for k in 1:l
                bound = first(_majorants(q, length(q) - 1, r.z, Val(1)))
                if abs(evalpoly(r.z, q)) > bound * backward + extra
                    valid = false
                    break
                end
                q = _polyderivative(q)
                candidate && (extra *= (model.order + 1) / abs(r.z))
            end
            valid && return r
        end
    end
    return _polish(p, seed, 1, zero(S), tol)
end

function _roots(v, tol, cluster = tol.cluster, model = AlgebraicRoots())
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
        r = _group(p, roots, indices, tol, cluster, model, b)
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
    return _roots(a.q[1:(a.n + 1)], tol, tol.cluster, a)
end

# For a sole pole the ratios furnish an overdetermined independent
# estimate of its location. Check every coefficient before using this
# much tighter structured error in place of a table comparison.
function _single_mode(a, r)
    (a.kernel isa PadeKernel && r.count == a.n && a.order >= r.count && !iszero(a.data[2])) || return NoFit()
    tol = _settings(a.kernel, eltype(a.data))
    z = r.count * float(a.data[1]) / float(a.data[2])
    iszero(z) && return NoFit()
    for i in 1:a.order
        left = i * z * float(a.data[i + 1])
        right = (r.count + i - 1) * float(a.data[i])
        abs(left - right) <= tol.refine * (abs(left) + abs(right)) || return NoFit()
    end
    return z
end

# Is ten times the estimate at depth x, which is what a read may be off by, small
# compared with the size of the feature?
_beyond(a, x, size) = !(10a.profile(x) < size)

function _feature(a, r, l, lead, res, small, close, others, mates; supported = false)
    S = typeof(r.error)
    k = r.count
    ρ = abs(r.z) / (a.order + 1)
    err = r.error
    uncertain = r.unresolved || a.suspect
    δ = _perturbation(a, r.z)
    c = abs(last(_horner(a.q, a.n, r.z, Val(k + 1))))
    # The polished centre solves D^(k-1)q=0. Bound perturbations of this
    # derivative on the local scale ρ, with the factor ten allowed for reads.
    single = _single_mode(a, r)
    if !(single isa NoFit)
        err += abs(single - r.z) + eps(S) * abs(single) * (a.order + 1)
    elseif iszero(c) || !isfinite(δ)
        uncertain = true
    else
        err += 10δ * inv(ρ)^(k - 1) / (k * c)
    end
    uncertain |= !(err < ρ)
    # A multiple pole which the table cannot resolve appears as a simple one nearby, and the
    # linear bound knows nothing of the other order. Its error is then a notable part of ρ.
    # The density fixes the order for tau.
    uncertain |= a.kernel isa PadeKernel && k == 1 && !(10err < ρ)
    # The linear bound fails if a neighbouring root is that close. Two simple poles
    # within 2ρ may stand for one double pole.
    uncertain |= any(s -> s.z != r.z && abs(s.z - r.z) < 4err, others)
    uncertain |= any(s -> s.z != r.z && abs(s.z - r.z) < 2ρ, mates)
    extrapolated = _beyond(a, r.z * (1 - inv(S(a.order + 1))), S(abs(lead) / (a.scale * ρ)^l))
    z, error = _place(a, r.z, err)
    return Feature{S}(z, l, lead, res, error, small, close, extrapolated, uncertain, supported)
end
function singularities(a::Model{<:TauKernel})
    tol = _settings(a.kernel, eltype(a.q))
    d = a.kernel.density
    poles = _poles(a, tol)
    return map(poles) do r
        l = _height(d)
        lead = _logweight(d) * r.count
        for i in 1:(l - 1)
            lead *= -i
        end
        _feature(a, r, l, lead, l == 1 ? lead : zero(lead), false, false, poles, ())
    end
end
# The residue of a multiple pole is the (l-1)st divided derivative of
# p divided by the deflated denominator.
function _laurent(p, q, z, l)
    for _ in 1:l
        t = similar(q, promote_type(eltype(q), typeof(z)), length(q) - 1)
        t[end] = q[end]
        for j in (length(t) - 1):-1:1
            t[j] = q[j + 1] + z * t[j + 1]
        end
        q = t
    end
    h = _divide(_horner(p, length(p) - 1, z, Val(l)), _horner(q, length(q) - 1, z, Val(l)), Val(l))
    return first(h), last(h)
end
# A ray carrying at least three alternating pole-zero pairs is
# evidence for a cut. Ignore near-coincident Froissart pairs.
function _cut_axis(poles, zeros, N, tol)
    for seed in poles
        axis = seed.z / abs(seed.z)
        previous = zero(abs(seed.z))
        count = 0
        for r in poles
            w = r.z / axis
            (real(w) > 0 && abs(imag(w)) * (N + 1) <= real(w)) || continue
            if !iszero(previous)
                for z in zeros
                    v = z.z / axis
                    if previous < real(v) < real(w) && abs(imag(v)) * (N + 1) <= real(v) &&
                            min(real(v) - previous, real(w) - real(v)) > tol.distance * real(v)
                        count += 1
                        break
                    end
                end
            end
            previous = real(w)
        end
        count >= 3 && return axis
    end
    return NoFit()
end

_trusted(p) = !(p.spurious || p.extrapolated || p.uncertain)
function _analysis(a::Model{<:PadeKernel})
    tol = _settings(a.kernel, eltype(a.q))
    p = complex.(float.(_numerator(a)))
    q = complex.(float.(a.q[1:(a.n + 1)]))
    S = _measuretype(eltype(a.p))
    info = _radius(a.data, a.order, a.scale)
    results = Union{Feature{S}, CutFeature{S}}[]
    a.n == 0 && return info, results
    zeros = all(iszero, p) ? _Root{S}[] : _roots(p, tol)
    poles = _poles(a, tol)
    cancelled(r) = any(x -> abs(x.z - r.z) <= tol.distance * abs(r.z), zeros)
    mates = filter(!cancelled, poles)
    features = map(poles) do r
        lead, res = _laurent(p, q, r.z, r.count)
        scale = maximum(i -> abs(float(a.data[i + 1])) * abs(r.z)^i, 0:min(a.order, 2))
        small = abs(lead) <= tol.residue * scale * abs(r.z)^r.count
        strong = info isa RadiusEstimate && info.kind == Pole && info.exponent_error < 1 &&
            abs(info.exponent + r.count) <= info.exponent_error &&
            abs(info.distance - a.scale * abs(r.z)) <= info.uncertainty + sqrt(eps(S)) * info.distance
        # A tiny residue can be real if the jet independently resolves
        # its pole. Preserve both raw flags and record that evidence.
        _feature(a, r, r.count, lead * a.scale^r.count, res * a.scale, small, cancelled(r), poles, mates; supported = strong)
    end
    # The poles that stand for a cut move with the order. A pole whose location is
    # certain is none of them, also if it is one of a row.
    loose = poles[map(!_trusted, features)]
    axis = _cut_axis(loose, zeros, a.order, tol)
    if !(axis isa NoFit)
        chain = [
            r for r in loose if abs(r.z / abs(r.z) - axis) * (a.order + 1) <= 2 && !cancelled(r)
        ]
        isempty(chain) && throw(KernelFailure("Unresolved pole-zero chain. Increase the jet precision."))
        distance = abs(first(chain).z) * a.scale
        width = distance / sqrt(S(a.order + 1))
        x = first(chain).z * (1 - inv(S(a.order + 1)))
        value = first(_horner(p, length(p) - 1, x, Val(1))) / first(_horner(q, a.n, x, Val(1)))
        hint = _beyond(a, x, S(abs(value)))
        if info isa RadiusEstimate && info.kind != Pole && abs(info.distance - distance) <= width
            width = max(width, info.uncertainty)
            distance = info.distance
            hint = false
        else
            if info isa RadiusEstimate
                width = max(width, abs(info.distance - distance) + info.uncertainty)
            end
            info = UnresolvedRadius(distance, width)
        end
        push!(results, CutFeature{S}(a.centre + distance * axis, axis, width, length(chain), hint))
        features = features[map(r -> !(r in chain), poles)]
    end
    append!(results, features)
    if info isa UnresolvedRadius
        i = findfirst(_trusted, results)
        if i !== nothing
            distance = abs(results[i].location - a.centre)
            info = UnresolvedRadius(distance, max(info.uncertainty, abs(distance - info.distance)))
        end
    end
    return info, results
end
radius(a::Model{<:PadeKernel}) = _public_radius(first(_analysis(a)))
singularities(a::Model{<:PadeKernel}) = last(_analysis(a))
function functionzeros(a::Model)
    tol = _settings(a.kernel, eltype(a.q))
    num = _numerator(a)
    roots = _roots(num, tol)
    if a.kernel isa TauKernel
        poles = _poles(a, tol)
        filter!(r -> !any(s -> s.count > 1 && abs(s.z - r.z) <= tol.cluster * abs(s.z), poles), roots)
    end
    return map(roots) do r
        # Perturb the local zero by the same factor-ten model used
        # for reads. A k-fold zero moves on the kth-root scale.
        q = abs(_den(a.profile, r.z))
        k = r.count
        c = abs(last(_horner(num, length(num) - 1, r.z, Val(k + 1))))
        if a.kernel isa TauKernel
            d = a.kernel.density
            q = q^_height(d)
            d isa LogDensity || (c *= abs(_logweight(d)) / a.scale^_height(d))
        end
        S = typeof(r.error)
        ρ = abs(r.z) / (a.order + 1)
        e = errorprofile(a)(r.z)
        bad = r.unresolved || a.suspect || iszero(c) || iszero(q) || !isfinite(e)
        err = bad ? r.error : r.error + (10e * q / c)^(one(S) / k)
        # A zero at the centre has the resolution of the scale h.
        bad |= !(err < max(ρ, a.profile.h / (a.order + 1)))
        bad |= any(s -> s.z != r.z && abs(s.z - r.z) < 4err, roots)
        z, error = _place(a, r.z, err)
        zeroth = zero(r.z)
        Feature{S}(z, k, zeroth, zeroth, error, false, false, _beyond(a, r.z, c / q * max(ρ, a.profile.h / (a.order + 1))^k), bad, false)
    end
end
