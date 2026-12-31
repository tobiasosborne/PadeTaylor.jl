# The odd Borel transform of an even inverse-power series. No ODE is
# assumed. The first pair of singularities must be inverse square roots.
# All three expansions start from the same finite formal series.
struct BorelPlane{T}
    action::Complex{T}
    action_error::T
    exponent::T
    stokes::Complex{T}
    stokes_error::T
    disc::Vector{T}
end

# Write B(p) = p F(p²), s = 1 - √(1 - p²/q). At q = A² the function
# G(s) = (1-s) F(q s(2-s)) is regular at s = 1. Its high coefficients
# decay geometrically. A small relative error in q adds a double pole at
# first order, with coefficients growing linearly. This makes [s^m]G = 0
# an exponentially accurate equation for q. Evaluate it and q∂q in O(m)
# using the coefficients of (2s-s²)^j.
function _borel_equation(b, q, m)
    u = d = zero(q)
    for k in (m-1):m
        w = (k == m ? 1 : -1) * (2q)^k
        for j in k:-1:cld(k, 2)
            v = w * b[j+1]
            u += v
            d += j * v
            w *= -(2j-k) * (2j-k-1) / (4q * j * (k-j+1))
        end
    end
    return u, d
end

function _borel_action(b, m)
    # The first two terms of the ratio are (1 - (1+α)/m)/q.
    r = b[m+1] / b[m]
    λ = m * r - (m-1) * b[m] / b[m-1]
    α = m * (1 - r / λ) - 1
    abs(α + 1//2) < 1//4 ||
        throw(ArgumentError("The Borel coefficients do not resolve an inverse square root."))
    q = inv(λ)
    best, err = q, oftype(q, Inf)
    for _ in 1:16
        u, d = _borel_equation(b, q, m)
        δ = u / d
        abs(δ) < err || break
        best, err = q, abs(δ)
        t = q * (1 - δ)
        t == q && break
        q = t
    end
    err < inv(m*m) || throw(KernelFailure("Borel action unresolved. Increase the input precision or order."))
    return best
end

# Horner substitution by a quadratic, then multiplication by 1-s.
function _borel_open(b, q, n)
    g = fill(zero(q), n)
    g[1] = b[n]
    for i in (n-1):-1:1
        for j in (n+1-i):-1:3
            g[j] = q * (2g[j-1] - g[j-2])
        end
        g[2] = 2q * g[1]
        g[1] = b[i]
    end
    for j in n:-1:2
        g[j] -= g[j-1]
    end
    return g
end

# The slit plane maps to |w|<1 with p = 2Aw/(1+w²). Re-expand G
# at s = 2w²/(1+w²) using a signed binomial transform.
function _borel_disc(g)
    d = copy(g)
    for j in eachindex(d)
        d[j] = ldexp(d[j], j-1)
    end
    for i in 2:(length(d)-1), j in length(d):-1:(i+1)
        d[j] -= d[j-1]
    end
    return d
end

function _borel_build(c, n, ::Type{T}) where {T}
    b = Vector{T}(undef, n)
    f = one(T)
    for k in 1:n
        b[k] = T(c[k]) / f
        f *= 2k * (2k+1)
    end
    all(isfinite, b) || throw(ArgumentError("Use finite coefficients of sufficient precision."))
    q = _borel_action(b, n-1)
    A = sqrt(complex(q))
    g = _borel_open(b, q, n)
    d = _borel_disc(g)
    all(isfinite, d) || throw(KernelFailure("Borel re-expansion overflow. Use BigFloat or rescale the series."))
    # Extrapolate the power independently from coefficient ratios.
    k = min(n ÷ 4, 24)
    α = [j * (1 - q * b[j+1]/b[j]) - 1 for j in (n-k-1):(n-1)]
    for i in 1:k, j in 1:(k+1-i)
        m = n - k - 2 + j
        α[j] = ((m+i)*α[j+1] - m*α[j]) / i
    end
    # B ~ A√(A/2) G(1) / √(A-p), with the square root reached from 0.
    S = im * A * sqrt(2T(π) * A) * sum(g)
    for j in 1:n
        b[j] *= q^(j-1)
    end
    return (; A, S, α=first(α), raw=b, opened=g, disc=d)
end

# Each branch chart has its own inverse. The branch at the first positive
# or negative action is uniformized by r = √(1-(p/A)²). Its centre is
# r = 1/2, where the direct series and the disc chart can also be read.
struct BorelCoordinate{T} <: Coordinate
    action::Complex{T}
    basis::Symbol
    side::Int
end

# Choose the lower bank on the positive cut even for a signed zero.
function _borel_root(x)
    u = 1 - x*x
    return sqrt(isreal(u) ? complex(real(u)) : u)
end

function to_local(φ::BorelCoordinate, p::Number)
    x = p / φ.action
    φ.basis === :raw && return x
    r = _borel_root(x)
    return φ.basis === :disc ? x/(1+r) : r - 1//2
end
function from_local(φ::BorelCoordinate, t::Number)
    A = φ.action
    φ.basis === :raw && return A*t
    φ.basis === :opened && return φ.side*A*_borel_root(complex(t + 1//2))
    iszero(1+t*t) && throw(CoordinateSingularity(φ, t))
    return 2A*t/(1+t*t)
end
function local_derivative(φ::BorelCoordinate, p::Number)
    A = φ.action
    φ.basis === :raw && return inv(A)
    x = p / A
    r = _borel_root(x)
    iszero(r) && throw(CoordinateSingularity(φ, p))
    return φ.basis === :disc ? inv(A*r*(1+r)) : -x/(A*r)
end

struct BorelSection{T} <: Approximant
    coordinate::BorelCoordinate{T}
    coefficients::Vector{T}
    sheet::Int
end
function _borel_parameter(a::BorelSection, p)
    φ = a.coordinate
    x = p / φ.action
    φ.basis === :raw && return x*x, one(x)
    r = _borel_root(x)
    φ.basis === :disc && return (x/(1+r))^2, r
    return a.sheet == 1 ? (x*x/(1+r), r) : (1+r, -r)
end
function (a::BorelSection)(p)
    z, r = _borel_parameter(a, p)
    iszero(r) && throw(CoordinateSingularity(a.coordinate, p))
    return p * evalpoly(z, a.coefficients) / r
end
derivatives(a::BorelSection, p, ::Val{1}) = (a(p),)
function derivatives(a::BorelSection, p, ::Val{2})
    φ = a.coordinate
    z, r = _borel_parameter(a, p)
    iszero(r) && throw(CoordinateSingularity(φ, p))
    f, df = _horner(a.coefficients, length(a.coefficients)-1, z, Val(2))
    u = p*f/r
    c = p/φ.action^2
    dr = φ.basis === :raw ? zero(c) : -c/r
    dz = φ.basis === :raw ? 2c : φ.basis === :disc ? -2dr/(1+r)^2 : -dr
    return u, (f + p*df*dz - u*dr)/r
end
singularities(a::BorelSection) = [(; location=s*a.coordinate.action, exponent=-1//2) for s in (-1,1)]
state(::BorelPlane, c::Chart, p) = (c(p),)

# Compare independent orders, including re-fitting the action. The geometric
# tail presumes no further singularity for |s| < 2 (or |w| < 1 on the
# principal sheet). These are estimates, not validated enclosures.
struct BorelEstimate{T}
    fine::BorelSection{T}
    coarse::BorelSection{T}
    radius::T
    tail::T
    norm::T
    noise::T
end

function BorelEstimate(a::BorelSection{T}, other) where {T}
    v = a.coefficients
    n = length(v)
    r = a.coordinate.basis === :opened ? T(2) : one(T)
    tail = maximum(j -> abs(v[j])*r^(j-1), (n-7):n)
    # Coefficient cancellation in the two re-expansions grows at most
    # like (1+√2)^j and (3+2√2)^j respectively for bounded raw data.
    λ = a.coordinate.basis === :raw ? one(T) :
        a.coordinate.basis === :opened ? 1+sqrt(T(2)) : 3+2sqrt(T(2))
    return BorelEstimate(a, other, r, tail, maximum(abs, v), λ)
end
function _borel_error(e::BorelEstimate{T}, p) where {T}
    a, b = e.fine, e.coarse
    z, r = _borel_parameter(a, p)
    ρ = abs(z) / e.radius
    (ρ < 1 && !iszero(r)) || return T(Inf)
    w, s = _borel_parameter(b, p)
    iszero(s) && return T(Inf)
    n = length(a.coefficients)
    tail = e.tail * ρ^n / (1-ρ)
    roundoff = n^2*eps(T)*e.norm*max(one(T), (e.noise*abs(z))^(n-1))
    gap = abs(p)*abs(evalpoly(z, a.coefficients)/r - evalpoly(w, b.coefficients)/s)
    return 8 * (gap + abs(p/r)*(tail + roundoff))
end
(e::BorelEstimate)(t) = _borel_error(e, from_local(e.fine.coordinate, t))

struct BorelDomain{E,T}
    estimate::E
    tol::T
end
function Base.in(p::Number, d::BorelDomain)
    isfinite(p) || return false
    φ = d.estimate.fine.coordinate
    φ.side == 0 || φ.side*real(p/φ.action) > 0 || return false
    return _borel_error(d.estimate, p) <= d.tol
end

function _borel_chart(fine, coarse, basis, side, sheet, tol, germ_tol)
    function section(v)
        φ = BorelCoordinate(v.A, basis, side)
        return BorelSection(φ, getproperty(v, basis), sheet)
    end
    a = section(fine)
    e = BorelEstimate(a, section(coarse))
    return Chart(a.coordinate, a; domain=BorelDomain(e,tol), germ_domain=BorelDomain(e,germ_tol),
                 profile=ErrorProfile(e; tol, germ_tol), provenance=(; basis, side), sheet)
end

"""
    borel_atlas(c; tol=1e-10, germ_tol=tol/100)

Build an atlas of `B(p) = ∑ c[n] p^(2n-1)/(2n-1)!` from the nonconstant
terms of `∑ c[n] x^(-2n)`. The real series must have a first pair of
inverse square root singularities ±A, real or imaginary. The method fits A
from the data. Use the same precision to produce `c` and to build the atlas.
The signed binomial transforms need guard digits. At most `precision(T)÷3`
terms are used, so for 240 terms use at least 720-bit BigFloat arithmetic.

The direct Taylor chart, slit-plane chart and both sides of the two first
branch points use the same physical Borel variable. Sheet 1 is principal,
sheet 2 is reached around either first branch point. On a ray past a branch
point the principal value is taken from below in units of that action.
The opened charts assume analyticity of the regularized function for
`|1-√(1-(p/A)²)| < 2` and the disc chart assumes analyticity off the cuts.
"""
function borel_atlas(c::AbstractVector{<:Real}; tol=1e-10, germ_tol=tol/100)
    Base.require_one_based_indexing(c)
    T = float(eltype(c))
    n = min(length(c), precision(T) ÷ 3)
    n >= 12 || throw(ArgumentError("Supply at least 12 coefficients at 36 or more bits."))
    fine = _borel_build(c, n, T)
    coarse = _borel_build(c, n-4, T)
    data = BorelPlane(fine.A, 8abs(fine.A-coarse.A), fine.α,
                      fine.S, 8abs(fine.S-coarse.S), fine.disc)
    B = Atlas(data; tol=T(tol), germ_tol=T(germ_tol), scale=one(T), T)
    for basis in (:raw, :disc)
        glue!(B, _borel_chart(fine, coarse, basis, 0, 1, B.tol, B.germ_tol))
    end
    for sheet in 1:2, side in (-1, 1)
        glue!(B, _borel_chart(fine, coarse, :opened, side, sheet, B.tol, B.germ_tol))
    end
    return B
end

"""
    stokes_constant(B)

For a Borel atlas, the multiplier of `exp(-Ax)/√x` in the upper minus
lower lateral Laplace sum for a positive action. The normalization is
`2im√π lim_{p→A} √(A-p) B(p)` on the radial approach. For complex A use
the principal square root of A. The order comparison is `B.problem.stokes_error`.
"""
stokes_constant(B::Atlas{<:BorelPlane}) = B.problem.stokes

"""
    borel_monodromy(B, loop)

Lift a closed polygonal path around one first branch point. All vertices
must lie in its open disc of radius |A|, excluding the other singularities,
and each lifted vertex must be readable at the atlas tolerance. The word
uses the outward cut at the encircled action. Both orientations exchange
the sheets once, and two turns return the initial value.
"""
function borel_monodromy(B::Atlas{<:BorelPlane}, loop)
    path = _path_vertices(loop)
    !isempty(path) && first(path) == last(path) || throw(ArgumentError("Supply a closed loop."))
    A = B.problem.action
    a = real(first(path)/A) > 0 ? A : -A
    all(p -> abs(p-a) < abs(A), path) ||
        throw(ArgumentError("Keep the loop inside the disc about one action of radius |A|."))
    plane = PuncturedPlane([a]; direction=a)
    word = SheetWord()
    p = first(path)
    values = [B(p; sheet=1)]
    sheets = [1]
    for z in Iterators.drop(path, 1)
        word *= sheetword(plane, (p,z))
        label = isodd(winding(word,1)) ? 2 : 1
        push!(sheets, label)
        push!(values, B(z; sheet=label))
        p = z
    end
    return (; word, sheets, values)
end
