@enum SingularityKind Pole Algebraic Logarithmic
struct RadiusEstimate{S}
    kind::SingularityKind
    distance::S
    exponent::S
    uncertainty::S
    exponent_error::S
end
struct NoSingularity end
struct UnresolvedRadius{S}
    distance::S
    uncertainty::S
end
struct NoFit end

# An inconclusive type still gives a length unit for chart growth.
# Use an occupied secant well separated from the final index.
function _unresolved(u, N, R)
    i = _previous(u, N)
    S = _measuretype(eltype(u))
    j = _previous(u, max(0, i ÷ 2))
    r = if i > j >= 0
        S(R) * (abs(float(u[j + 1])) / abs(float(u[i + 1])))^(one(S) / (i - j))
    else
        S(R)
    end
    return UnresolvedRadius(r, r)
end

function radius(a::ClosedForm)
    isempty(a.poles) && return NoSingularity()
    p = first(a.poles)
    d = abs(p.location)
    for x in a.poles
        if abs(x.location) < d
            p, d = x, abs(x.location)
        end
    end
    return RadiusEstimate(Pole, d, -oftype(d, p.multiplicity), oftype(d, p.error), zero(d))
end

# A conjugate pair contributes Aλ^k + conj(Aλ^k). The determinant of
# consecutive samples has a constant ratio even at a zero of a sample.
function _pairfit(u, i)
    a, b, c, d = ntuple(j -> float(u[i + j - 3]), 4)
    Δ = b * b - a * c
    iszero(Δ) && return NoFit()
    r, s = (c * b - a * d) / Δ, (c * c - b * d) / Δ
    # A nearly repeated characteristic root can round to a conjugate
    # pair. Require a resolved discriminant before assigning simple poles.
    S = typeof(real(s))
    e = sqrt(eps(S))
    (
        real(s) > 0 && abs(imag(s)) <= e * abs(s) && abs(imag(r)) <= e * sqrt(real(s)) &&
            4real(s) - abs2(r) > 4e * real(s)
    ) || return NoFit()
    err = zero(S)
    for k in (i - 4):i
        v, x, y = float(u[k + 1]), float(u[k]), float(u[k - 1])
        scale = abs(v) + abs(r * x) + abs(s * y)
        iszero(scale) && return NoFit()
        err = max(err, abs(v - r * x + s * y) / scale)
    end
    err <= e || return NoFit()
    return RadiusEstimate(Pole, inv(sqrt(real(s))), -one(S), (err + e) / sqrt(real(s)), e)
end

function _fit(u, i, g)
    # c_k/c_{k-g} ≈ λ^g(1 - g(α+1)/k). Exact for a binomial at g=1.
    v = float(u[i + 1]) / float(u[i - g + 1])
    w = float(u[i - g + 1]) / float(u[i - 2g + 1])
    λ = (i * v - (i - g) * w) / g
    return λ, v
end
function _factorial_decay(u, N)
    S = _measuretype(eltype(u))
    for g in 1:3
        ok, hits = true, 0
        for i in (N - 5):N
            iszero(u[i + 1]) && continue
            if i < 2g || iszero(u[i - g + 1]) || iszero(u[i - 2g + 1])
                ok = false
                break
            end
            r = abs(float(u[i + 1]) / float(u[i - g + 1]))
            s = abs(float(u[i - g + 1]) / float(u[i - 2g + 1]))
            ok &= (r / s)^(S(i) / g) < exp(-one(S) / 2)
            hits += 1
        end
        ok && hits >= 2 && return true
    end
    return false
end

# An exponent interval spanning a full order cannot distinguish pole
# multiplicities. Keep the usable scale while withholding a type.
function _public_radius(r)
    if r isa RadiusEstimate && r.exponent_error >= 1
        return UnresolvedRadius(r.distance, r.uncertainty)
    end
    return r
end
radius(a::Model) = _public_radius(_radius(a.data, a.order, a.scale))
function _radius(u, N, R)
    i = _previous(u, N)
    i <= 0 && return NoSingularity()
    i < 6 && return _unresolved(u, N, R)
    S = _measuretype(eltype(u))
    p = _pairfit(u, i)
    if p isa RadiusEstimate
        return RadiusEstimate(p.kind, p.distance * R, p.exponent, p.uncertainty * R, p.exponent_error)
    end
    _factorial_decay(u, i) && return NoSingularity()
    g = i - _previous(u, i - 1)
    if g >= 1 && i >= 4g && all(j -> !iszero(u[i - j * g + 1]), 1:4)
        λ, v = _fit(u, i, g)
        μ, w = _fit(u, i - g, g)
        ν, _ = _fit(u, i - 2g, g)
        if !iszero(λ) && !iszero(μ)
            δ = max(abs(λ - μ), abs(ν - μ)) / abs(λ) + eps(S) * i^2
            α = (1 - v / λ) * (S(i) / g) - 1
            β = (1 - w / μ) * (S(i - g) / g) - 1
            err = max(abs(α - β), δ * i / g)
            if δ * i < 1 && abs(imag(α)) <= err && err < 1
                r = S(R) / abs(λ)^(one(S) / g)
                # Independently remove the fitted algebraic power from
                # three consecutive ratios and take the root of their
                # product. Disagreement widens the radius uncertainty.
                x = real(α)
                ratio = abs(float(u[i + 1]) / float(u[i - 3g + 1]))
                for k in (i - 2g):g:i
                    factor = abs(1 - g * (1 + x) / k)
                    iszero(factor) && return _unresolved(u, N, R)
                    ratio /= factor
                end
                root = S(R) / ratio^(one(S) / (3g))
                isfinite(root) || return _unresolved(u, N, R)
                label = if abs(x) <= err
                    Logarithmic
                elseif x < 0 && abs(x - round(x)) <= err
                    Pole
                else
                    Algebraic
                end
                uncertainty = max(r * δ / g, abs(root - r))
                # Adjacent fits share nearly all their data. If a
                # nonintegral power drifts across the tail, widen the
                # interval to include a competing singularity.
                if (label != Pole && err > sqrt(eps(S))) || err > inv(sqrt(S(i)))
                    uncertainty = max(uncertainty, r / sqrt(S(i)))
                    err = max(err, one(S))
                end
                return RadiusEstimate(label, r, x, uncertainty, err)
            end
        end
    end
    return _unresolved(u, N, R)
end
