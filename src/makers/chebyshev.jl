# The parameter of the confocal ellipse through t. The inverse Joukowski
# map has two roots with product one. Use the larger to avoid cancellation.
@inline function _bernstein(t)
    isreal(t) && abs(real(t)) <= 1 && return one(float(real(t)))
    w = sqrt(complex(t - 1)) * sqrt(complex(t + 1))
    return max(abs(t + w), abs(t - w))
end

# Extrapolate a correction measured by re-collocation at a higher degree.
# |T_j(t)| ≤ ρ^j. For terms we did not measure, continue the observed
# geometric decay per block of extra modes. This is an estimate, as for
# the Taylor and Padé tails, not a certified analytic continuation.
struct SpineProfile{R}
    correction::R
    rounding::R
    growth::R
    degree::Int
    extra::Int
end

function _ellipse_error(p::SpineProfile{R}, ρ) where {R}
    ρ < p.growth || return R(Inf)
    rem = 1 - (ρ / p.growth)^p.extra
    return (p.rounding + p.correction * ρ^p.extra / rem) * ρ^p.degree
end
(p::SpineProfile)(t) = _ellipse_error(p, _bernstein(t))
function radial_error(p::SpineProfile, r::Real)
    r >= 0 || throw(ArgumentError("Supply a nonnegative depth."))
    # A few ulps outwards, to dominate the rounding of `_bernstein`, which the powers magnify.
    return _ellipse_error(p, (r + hypot(one(r), r)) * (1 + 4eps(float(typeof(r)))))
end

function _spine_level(p::SpineProfile{R}, tol) where {R}
    isfinite(_tolerance(tol)) || throw(ArgumentError("Supply a finite tolerance."))
    f(ρ) = _ellipse_error(p, ρ)
    lo, hi = one(R), p.growth
    f(lo) <= tol || throw(KernelFailure("Empty read domain. Refine the spine or increase precision."))
    return _last(f, R(tol), lo, hi, f(lo), R(Inf))
end

function read_domain(p::SpineProfile{R}, tol) where {R}
    ρ = _spine_level(p, tol)
    return ρ > 1 ? BernsteinEllipse(-one(R), one(R), ρ) : Segment(-one(R), one(R))
end
function radius_at(p::SpineProfile, tol)
    ρ = _spine_level(p, tol)
    return (ρ - inv(ρ)) / 2
end
function radius_at(p::SpineProfile, tol, direction)
    isfinite(direction) && !iszero(direction) || throw(ArgumentError("Supply a finite nonzero direction."))
    b = radius_at(p, tol)
    w = direction / abs(direction)
    iszero(imag(w)) && return hypot(1, b)
    return inv(hypot(real(w) / hypot(1, b), imag(w) / b))
end

"""
    ChebyshevSpine <: Approximant

One panel of a [`spine`](@ref). Its Chebyshev coefficients are in the
coordinate `(z - centre)/scale` with endpoints −1 and 1, including on a
complex segment. `read_domain(a, tol)` gives the physical Bernstein ellipse
and `errorprofile(a)(t)` the estimated error at a local parameter.
"""
struct ChebyshevSpine{T,R} <: Approximant
    centre::T
    scale::T
    coefficients::Vector{T}
    profile::SpineProfile{R}
end
errorprofile(a::ChebyshevSpine) = a.profile

"""
    chebyshev_nodes(a, b, n)

The `n` points of the segment from `a` to `b` at which [`ChebyshevSpine`](@ref) takes its values.
"""
function chebyshev_nodes(a::Number, b::Number, n::Integer)
    m, h = float(a + b) / 2, float(b - a) / 2
    return [m + h * cospi(oftype(real(m), 2i - 1) / 2n) for i in 1:n]
end

"""
    ChebyshevSpine(values, a, b; error=0)

The interpolant of an analytic function from its values at `chebyshev_nodes(a, b, length(values))`, each
known to `error`. Its profile continues the observed geometric decay of the coefficients, and counts what is
omitted twice, since it is also folded back into the coefficients kept. Make it readable with `makechart(a; tol)`.
"""
function ChebyshevSpine(values::AbstractVector{V}, a::Number, b::Number; error=0) where {V}
    n = length(values)
    n >= 16 || throw(ArgumentError("Take at least sixteen values."))
    T = float(promote_type(V, typeof(a), typeof(b)))
    R = real(T)
    cosines = [cospi(R(j) / 2n) for j in 0:(4n - 1)]
    c = [sum(i -> values[i] * cosines[mod(k * (2i - 1), 4n) + 1], 1:n) * 2 / R(n) for k in 0:(n - 1)]
    c[1] /= 2
    rounding = 2n * R(error) + eps(R) * sum(k -> (4k^2 + 8) * abs(c[k]), 1:n)
    # The decay over the second half of the coefficients above the rounding, between the largest of eight at either end
    m = max(16, something(findlast(x -> abs(x) > rounding / n, c), 1))
    size, tail = maximum(abs, @view c[(m ÷ 2 - 7):(m ÷ 2)]), maximum(abs, @view c[(m - 7):m])
    ρ = clamp(iszero(tail) ? R(2) : (size / tail)^(one(R) / (m - m ÷ 2)), R(1.01), R(8))
    omitted = maximum(k -> abs(c[k]) * ρ^(k - 1 - n), (m - m ÷ 4):m)
    return ChebyshevSpine(T((a + b) / 2), T((b - a) / 2), convert(Vector{T}, c),
                          SpineProfile(2omitted, rounding, ρ, n - 1, 1))
end
singularities(::ChebyshevSpine) = ()
function read_domain(a::ChebyshevSpine, tol)
    ρ = _spine_level(a.profile, tol)
    l, r = a.centre - a.scale, a.centre + a.scale
    return ρ > 1 ? BernsteinEllipse(l, r, ρ) : Segment(l, r)
end
function radius(a::ChebyshevSpine)
    ρ = a.profile.growth
    b = abs(a.scale) * (ρ - inv(ρ)) / 2
    return UnresolvedRadius(b, b)
end
function evaluation_error(a::ChebyshevSpine, z)
    ρ = _bernstein((z - a.centre) / a.scale)
    return a.profile.rounding * ρ^a.profile.degree
end

# Clenshaw for the divided derivatives of sum c[j+1] T_j(t).
@inline function _chebjet(c, t, ::Val{D}) where {D}
    D > 0 || throw(ArgumentError("Request at least the value."))
    b = q = ntuple(_ -> zero(t + first(c)), Val(D))
    @inbounds for k in length(c):-1:2
        q, b = b, ntuple(i -> 2t * b[i] - q[i] + (i == 1 ? c[k] : 2b[i-1]), Val(D))
    end
    return ntuple(i -> t * b[i] - q[i] + (i == 1 ? c[1] : b[i-1]), Val(D))
end
@inline function derivatives(a::ChebyshevSpine, z, d::Val)
    t = (z - a.centre) / a.scale
    return _physical(_chebjet(a.coefficients, t, d), a.scale, d)
end
@inline (a::ChebyshevSpine)(z) = first(derivatives(a, z, Val(1)))

# Zeros of the polynomial, including non-real ones. The monomial conversion
# may be ill-conditioned at high degrees. Mark unsupported roots as such.
function functionzeros(a::ChebyshevSpine{T,R}) where {T,R}
    c = a.coefficients
    p, q = zeros(T, length(c)), zeros(T, length(c))
    for k in length(c):-1:2
        for j in length(c):-1:2
            q[j] = 2p[j-1] - q[j]
        end
        q[1] = c[k] - q[1]
        p, q = q, p
    end
    for j in length(c):-1:2
        q[j] = p[j-1] - q[j]
    end
    q[1] = c[1] - q[1]
    result = Feature{R}[]
    for root in _roots(q, KernelTolerance(R))
        z = a.centre + a.scale * root.z
        f, df = derivatives(a, z, Val(2))
        e = errorprofile(a)(root.z)
        err = abs(a.scale) * root.error + (abs(f) + e) / abs(df)
        good = root.count == 1 && !root.unresolved && err < abs(a.scale) / length(c)
        push!(result, Feature{R}(z, root.count, 0, 0, err, false, false, !isfinite(e), !good, false))
    end
    return result
end
