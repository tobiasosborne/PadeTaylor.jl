export Uniformiser, PuiseuxChart, puiseux, localvalue, ramification, branchpoints

"""
    Uniformiser(a, e; branch=0)

Local coordinate `t` with `x = a + t^e`. At `a = Inf` use `x = t^(-e)`.
The principal e-th root gives branch 0. Increasing `branch` by one multiplies
`t` by `exp(2πi/e)`, as on one positive circuit in the local base coordinate.
"""
struct Uniformiser{T <: AbstractFloat} <: Coordinate
    a::Complex{T}
    e::Int
    branch::Int
    function Uniformiser(a::Number, e::Integer; branch::Integer = 0)
        e > 0 || throw(InvalidDomain("Use a positive ramification index."))
        isfinite(a) || (isreal(a) && real(a) == Inf) ||
            throw(InvalidDomain("Use a finite base point or Inf."))
        T = float(real(typeof(a)))
        return new{T}(a, e, mod(branch, e))
    end
end

function _uniformiser_root(u, e, branch)
    (e == 1 || iszero(u)) && return u
    t = e == 2 ? sqrt(u) : exp(log(u) / e)
    return iszero(branch) ? t : t * cispi((2 * one(real(t))) * branch / e)
end
function to_local(φ::Uniformiser, x::Number)
    if isfinite(φ.a)
        isfinite(x) || throw(CoordinateSingularity(φ, x))
        u = x - φ.a
    else
        (iszero(x) || isnan(x)) && throw(CoordinateSingularity(φ, x))
        u = isfinite(x) ? inv(x + zero(φ.a)) : zero(φ.a)
    end
    return _uniformiser_root(u, φ.e, φ.branch)
end
function from_local(φ::Uniformiser, t::Number)
    isfinite(t) || throw(CoordinateSingularity(φ, t))
    isfinite(φ.a) && return φ.a + (t + zero(φ.a))^φ.e
    return iszero(t) ? φ.a : inv((t + zero(φ.a))^φ.e)
end
function local_derivative(φ::Uniformiser, x::Number)
    isfinite(x) || throw(CoordinateSingularity(φ, x))
    isfinite(φ.a) || return -to_local(φ, x) / x / φ.e
    φ.e == 1 && return one(x - φ.a)
    x == φ.a && throw(CoordinateSingularity(φ, x))
    return to_local(φ, x) / (φ.e * (x - φ.a))
end
natural_domain(φ::Uniformiser{T}) where {T} =
    isfinite(φ.a) ? Disc(φ.a, one(T)) : DiscExterior(zero(T), one(T))

"""
    PuiseuxChart

One place of a plane curve over a base point. Its parametrisation is
`x = from_local(chart.coordinate,t)`, `y = t^chart.shift * chart.series(t)`.
The shift is zero except at a pole of y. `chart(x; branch=k)` reads one of the
`ramification(chart)` determinations at a nearby x. The truncation order is
in t. No error bound or read radius is implied by the formal expansion.
"""
struct PuiseuxChart{T <: AbstractFloat}
    coordinate::Uniformiser{T}
    series::Series{Complex{T}}
    shift::Int
end
order(chart::PuiseuxChart) = order(chart.series) + chart.shift

"The local degree of the projection to the x-sphere."
ramification(chart::PuiseuxChart) = chart.coordinate.e
ramification(φ::Uniformiser) = φ.e

"Evaluate a Puiseux expansion at the local parameter t, including its pole factor."
function localvalue(chart::PuiseuxChart, t::Number)
    iszero(chart.shift) && return chart.series(t)
    iszero(t) && throw(DomainError(t, "This branch has a pole at t = 0."))
    return chart.series(t) / (t + zero(chart.coordinate.a))^(-chart.shift)
end
function (chart::PuiseuxChart)(x::Number; branch::Integer = chart.coordinate.branch)
    φ = chart.coordinate
    t = branch == φ.branch ? to_local(φ, x) : to_local(Uniformiser(φ.a, φ.e; branch), x)
    return localvalue(chart, t)
end

# Translate, tracking a coefficientwise absolute Horner majorant. Critical
# values can be rounded roots. Remove the residual left by this translation
# before constructing the Newton polygon, never by a global size threshold.
function _puiseux_translate!(v, a, rtol)
    iszero(a) && return
    bound = abs.(v)
    affine!(v, one(a), a)
    affine!(bound, one(real(a)), abs(a))
    for j in eachindex(v)
        abs(v[j]) <= rtol * bound[j] && (v[j] = zero(a))
    end
end

# Lower convex hull of (power of y, valuation of its coefficient in x).
function _puiseux_polygon(A)
    hull = Tuple{Int, Int}[]
    for j in axes(A, 2)
        i = findfirst(!iszero, view(A, :, j))
        isnothing(i) && continue
        x, y = j - 1, i - 1
        while length(hull) >= 2
            a, b = hull[end - 1]
            c, d = hull[end]
            (c - a) * (y - d) > (d - b) * (x - c) && break
            pop!(hull)
        end
        push!(hull, (x, y))
    end
    return hull
end

# Along an edge of slope -p/e we have e*i+p*j = w. Substituting
# x=t^e, y=t^p*u and dividing by t^w produces a polynomial Q(t,u).
# Its t=0 part is u^j₀ H(u^e). One e-th root of each nonzero root of H
# suffices: gcd(p,e)=1, so changing that root just rotates t.
function _puiseux_edge(A, left, right)
    l, a = left
    r, b = right
    g = gcd(r - l, a - b)
    e, p = div(r - l, g), div(a - b, g)
    w = e * a + p * l
    m, d = size(A, 2) - 1, size(A, 1) - 1
    Q = zeros(eltype(A), e * d + max(0, p * m) - w + 1, m + 1)
    for j in 0:m, i in 0:d
        c = A[i + 1, j + 1]
        iszero(c) && continue
        Q[e * i + p * j - w + 1, j + 1] = c
    end
    return Q, e, p, Q[1, (l + 1):e:(r + 1)]
end

# Multiply by t^offset, retaining the Laurent expansion through degree n.
function _puiseux_shift(v, offset, n)
    offset <= 0 && return (offset, v[1:(n - offset + 1)])
    out = zeros(eltype(v), n + 1)
    offset <= n && copyto!(out, offset + 1, v, 1, n - offset + 1)
    return 0, out
end

function _puiseux_places(A::Matrix{Complex{T}}, count, n, rtol, depth, limit) where {T}
    depth <= limit || throw(ArgumentError("Unresolved multiple branch. Check that the curve is reduced and increase precision."))
    out = Tuple{Int, Int, Vector{Complex{T}}}[]
    hull = _puiseux_polygon(A)
    isempty(hull) && throw(ArgumentError("The transformed equation vanishes. Check precision."))
    j₀ = first(hull)[1]
    j₀ > 1 && throw(ArgumentError("The equation has a repeated component through this point."))
    j₀ == 1 && push!(out, (1, 0, zeros(Complex{T}, n + 1)))  # y identically zero
    for i in 2:length(hull)
        left, right = hull[i - 1], hull[i]
        # At a recursive step v = u-c must tend to zero.
        depth > 0 && left[2] <= right[2] && continue
        Q, e, p, H = _puiseux_edge(A, left, right)
        for (μ, mult) in _curve_roots(H)
            c = _uniformiser_root(μ, e, 0)
            if mult == 1
                u = p >= n ? [c] : jet(AlgebraicCurve(Q), zero(c), c, one(T), n - p).coefficients
                shift, coeffs = _puiseux_shift(u, p, n)
                push!(out, (e, shift, coeffs))
            else
                B = copy(Q)
                for k in axes(B, 1)
                    _puiseux_translate!(view(B, k, :), c, rtol)
                end
                # A pole of order -p becomes a pole of order -pE under
                # t = s^E. The local degree E is at most the multiplicity.
                tail = n + max(0, -p * mult)
                for (E, _, v) in _puiseux_places(B, mult, tail, rtol, depth + 1, limit)
                    v[1] = c
                    shift, coeffs = _puiseux_shift(v, p * E, n)
                    push!(out, (e * E, shift, coeffs))
                end
            end
        end
    end
    sum(first, out; init = 0) == count ||
        throw(ArgumentError("Failed to separate all places above the fibre. Increase precision or adjust rtol."))
    return out
end

"""
    puiseux(C, a[, T]; order=32, rtol=...)

Expand every place of `C` above `a` (including `a = Inf`) by recursive Newton
polygons and implicit jets. A place of ramification e represents e sheets.
Use the working floating type `T` for the coefficients of the result.
`rtol` controls removal of numerical cancellation in translations, relative
to the absolute majorant of each translated coefficient. With approximate
input, verify close branches at higher precision.

```jldoctest
julia> C = AlgebraicCurve((0,3)=>1, (2,0)=>-1);

julia> h = only(puiseux(C, 0; order=5));

julia> ramification(h), h.series[2] ≈ 1, h(1/8) ≈ 1/4
(3, true, true)
```
"""
function puiseux(C::AlgebraicCurve{S}, a::Number,
                 ::Type{T} = float(real(promote_type(S, typeof(a))));
                 order::Integer = 32, rtol::Real = 32 * (xdegree(C) + ydegree(C) + 1) * eps(T)) where {S, T <: AbstractFloat}
    order >= 0 || throw(ArgumentError("Use a nonnegative order in t."))
    0 <= rtol < 1 || throw(ArgumentError("Use 0 ≤ rtol < 1."))
    z = Uniformiser(Complex{T}(a), 1).a
    A = Complex{T}.(C.coefficients)
    if isfinite(z)
        for j in axes(A, 2)
            _puiseux_translate!(view(A, :, j), z, rtol)
        end
    else
        # Clear the x-denominator in P(1/s,y).
        reverse!(A; dims = 1)
    end
    limit = (xdegree(C) + ydegree(C) + 1)^2
    places = _puiseux_places(A, ydegree(C), Int(order), rtol, 0, limit)
    return [PuiseuxChart(Uniformiser(z, e), Series(v), shift) for (e, shift, v) in places]
end

"""
    branchpoints(C, T=Float64; include_infinity=false)

The x-values with a ramified place on the normalisation of C. Resolve the
[`criticalvalues`](@ref) by Newton polygons to discard unramified crossings
and poles. Set `include_infinity=true` to test the point at infinity too.
"""
function branchpoints(C::AlgebraicCurve, ::Type{T} = Float64; include_infinity::Bool = false) where {T <: AbstractFloat}
    values = criticalvalues(C, T)
    include_infinity && push!(values, Complex{T}(Inf))
    return filter!(x -> any(h -> ramification(h) > 1, puiseux(C, x, T; order = 0)), values)
end
