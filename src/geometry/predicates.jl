# The exact predicates.
#
# A point is carried as `Lifted(x, y, w, q)`: homogeneous coordinates with
# `w > 0` relative to a frame, and `q = w |p|²`. "Inside a disc" is then the sign
# of a form that is linear in the point (Lean: `mem_ball_iff_side`), which keeps
# both the rounding errors of the filter and the degree of the exact numbers low.

"""
    Filtered()
    Exact()

How a [`Cover`](@ref) evaluates its predicates. Both give the exact answer.
`Filtered()`, the default, computes in Float64 with rigorous error bounds and turns to exact
arithmetic only when a sign is in doubt. `Exact()` uses exact arithmetic throughout; it is
slower and serves as a check.

```jldoctest
julia> using PadeTaylor

julia> iscovered(Point(0), [Disc(0, 1)]; kernel = Filtered())
true

julia> iscovered(Point(0), [Disc(0, 1)]; kernel = Exact())
true
```
"""
struct Filtered end
@doc (@doc Filtered) struct Exact end

struct Lifted{K}
    x::K
    y::K
    w::K
    q::K
end

# A frame moves an origin to 0 and, for floats, scales by a power of two to the
# size of the objects at hand, so that nothing under- or overflows and the
# error bounds are relative to that size.
struct Frame{T, S}
    origin::Complex{T}
    scale::S
end

unitscale(e::Int) = ldexp(1.0, -clamp(e, -1000, 1000))

frame(::Filtered, o::Complex{Float64}, r) = Frame(o, unitscale(binexp(r)))
frame(::Filtered, o::Complex{T}, r) where {T} = Frame(o, exp2q(-binexp(r)))
frame(::Exact, o::Complex, r) = Frame(exact(o), nothing)

exp2q(e::Int) = e >= 0 ? Exact64(big(2)^e) : Exact64(1, big(2)^(-e))

"The ring element of a coordinate difference in a frame."
@inline function shifted(x::Float64, o::Float64, s::Float64)
    d = x - o
    return scaled(Approx(d, HALF_ULP * abs(d)), s)
end
shifted(x::Real, o::Real, s::Exact64) = toapprox((exact(x) - exact(o)) * s)
shifted(x::Real, o::Exact64, ::Nothing) = exact(x) - o

function toapprox(x::Exact64)
    v = tofloat(x)
    return Approx(v, (abs(v) * 2 * HALF_ULP + TINY) * INFLATE)
end

@inline function place(f::Frame, z::Complex)
    return shifted(real(z), real(f.origin), f.scale), shifted(imag(z), imag(f.origin), f.scale)
end

"The square of a length in a frame."
@inline square_in(f::Frame{T, Float64}, r::Float64) where {T} = square(Approx(r * f.scale, TINY))
@inline square_in(f::Frame{T, Float64}, r::Root{Float64}) where {T} =
    scaled(scaled(Approx(r.square), f.scale), f.scale)
square_in(f::Frame{T, Exact64}, r) where {T} = toapprox(exactsquare(r) * f.scale^2)
square_in(::Frame{T, Nothing}, r) where {T} = exactsquare(r)

"A constant of the problem that has no length, such as a Bernstein parameter."
constant(::Frame{T, Float64}, x::Float64) where {T} = Approx(x)
constant(::Frame{T, Exact64}, x::Real) where {T} = toapprox(exact(x))
constant(::Frame{T, Nothing}, x::Real) where {T} = exact(x)

# A direction: only its ratio of components matters, so it is not scaled.
direction(f::Frame, u::Complex) = (constant(f, real(u)), constant(f, imag(u)))

@inline one_in(::Frame{T, Float64}) where {T} = Approx(1.0)
one_in(::Frame{T, Exact64}) where {T} = Approx(1.0)
one_in(::Frame{T, Nothing}) where {T} = one(Exact64)
@inline zero_in(::Frame{T, Float64}) where {T} = Approx(0.0)
zero_in(::Frame{T, Exact64}) where {T} = Approx(0.0)
zero_in(::Frame{T, Nothing}) where {T} = zero(Exact64)

"The point `z` itself, as the origin of its own frame."
@inline origin(f::Frame) = Lifted(zero_in(f), zero_in(f), one_in(f), zero_in(f))

"""
Sign of `|p - c|² - r²`: negative exactly in the open disc.
Lean: `side_eq`, `mem_ball_iff_side`.
"""
@inline function side(f::Frame, p::Lifted, c::Complex, r)
    a, b = place(f, c)
    k = square(a) + square(b) - square_in(f, r)
    return sgn(p.q - twice(p.x * a + p.y * b) + p.w * k)
end
@inline side(f::Frame, p::Lifted, d::Disc) = side(f, p, d.center, d.radius)

# --- Crossings ---------------------------------------------------------------

@inline nowhere(f::Frame) = origin(f)

"""
Crossing `σ = ±1` of the circle of squared radius `ρ` about the origin of the
frame with the circle `(c, r)`; `σ = +1` is where the first circle, run
counterclockwise, leaves the second disc. Status `NO` when the circles do not
meet or are concentric; a point of tangency is reported once, as `σ = +1`.

The point may be used only if the status is `YES`. For `MAYBE` the circles touch or
nearly so, the rounded root says nothing, and no conclusion may be drawn from
the point, not even that it is off some piece of the boundary.
Lean: `mem_sphere_inter_sphere_iff`.
"""
@inline function crossing(f::Frame, ρ, c::Complex, r, σ::Int8)
    dx, dy = place(f, c)
    D = square(dx) + square(dy)
    N = D + ρ - square_in(f, r)
    Δ = twice(twice(D * ρ)) - square(N)
    s = sgn(Δ)
    s < 0 && return NO, liftcross(f, dx, dy, D, N, Δ, ρ, σ, Val(false))
    s == UNKNOWN && return MAYBE, liftcross(f, dx, dy, D, N, Δ, ρ, σ, Val(false))
    if s == 0 && (σ < 0 || sgn(D) == 0)
        return NO, liftcross(f, dx, dy, D, N, Δ, ρ, σ, Val(false))
    end
    return YES, liftcross(f, dx, dy, D, N, Δ, ρ, σ, Val(true))
end

@inline function liftcross(f, dx, dy, D, N, Δ, ρ, σ, ::Val{true})
    b = σ > 0 ? (-dy, dx) : (dy, -dx)
    w = twice(D)
    return Lifted(surd(N * dx, b[1], Δ), surd(N * dy, b[2], Δ), pad(w, Δ), pad(ρ * w, Δ))
end
@inline liftcross(f, dx, dy, D, N, Δ, ρ, σ, ::Val{false}) =
    (z = zero_in(f); o = one_in(f); Lifted(pad(z, z), pad(z, z), pad(o, z), pad(z, z)))

# An element of the base ring seen in the extension by `√Δ`.
@inline pad(a::Approx, ::Approx) = a
pad(a::R, Δ::R) where {R <: Scalar} = Surd{R}(a, zero(a), Δ)
pad(a::Exact64, Δ::Surd{Exact64}) = pad(embed(a, Δ), Δ)
Base.zero(p::Surd{R}) where {R} = Surd{R}(zero(p.a), zero(p.a), p.d)

"""
Crossing `σ = ±1` of the circle of squared radius `ρ` about the origin with the
line `{z : cross(z, u) = k}`. As for `crossing`, the point is meaningless unless the
status is `YES`. Lean: `mem_sphere_inter_line_iff`.
"""
@inline function linecrossing(f::Frame, ρ, ux, uy, k, σ::Int8)
    U = square(ux) + square(uy)
    Δ = -(square(k) - ρ * U) # `k` may live in the larger ring
    s = sgn(Δ)
    bx, by = σ > 0 ? (ux, uy) : (-ux, -uy)
    status = s < 0 ? NO : s == UNKNOWN ? MAYBE : (s == 0 && σ < 0) ? NO : YES
    status == YES || (Δ = zero(Δ))
    return status, Lifted(
            surd(k * uy, bx, Δ), surd(-(k * ux), by, Δ), pad(U, Δ), pad(ρ * U, Δ)
        )
end
@inline Base.zero(::Approx) = Approx(0.0)

"Offset of a line `cross(z, u) = k`: moved to the left of `u` (`τ = 1`) or to the right by `√w²`."
@inline offset(k::Approx, τ::Int8, w2::Approx, U::Approx) =
    τ == 0 ? k : (h = sqrt(w2 * U); τ > 0 ? k - h : k + h)
function offset(k::Exact64, τ::Int8, w2::Exact64, U::Exact64)
    return τ == 0 ? k : Surd{Exact64}(k, Exact64(-τ), w2 * U)
end

"The point of the circle about the origin nearest to `c`. Lean: `near`."
@inline function nearest(f::Frame, ρ, c::Complex)
    dx, dy = place(f, c)
    D = square(dx) + square(dy)
    sgn(D) == 1 || return basepoint(f, ρ)
    d = ρ * D
    z = zero_in(f)
    return Lifted(surd(z, dx, d), surd(z, dy, d), pad(D, d), pad(d, d))
end

"The point at angle zero of the circle about the origin."
@inline function basepoint(f::Frame, ρ)
    z, o = zero_in(f), one_in(f)
    return Lifted(surd(z, o, ρ), pad(z, ρ), pad(o, ρ), pad(ρ, ρ))
end

# --- Membership in closed domains -------------------------------------------
# Lean: `boxSet`, `mem_stadiumSet_iff_union`, `mem_sectorSet_iff_convex`,
# `mem_sectorSet_iff_reflex`, `mem_ellipseSet_iff`.

@inline contains(f::Frame, p::Lifted, d::ClosedDisc) = isnonpos(side(f, p, d.center, d.radius))

@inline function contains(f::Frame, p::Lifted, b::Box)
    lx, ly = place(f, complex(b.x0, b.y0))
    hx, hy = place(f, complex(b.x1, b.y1))
    s = min(isnonneg(sgn(p.x - p.w * lx)), isnonpos(sgn(p.x - p.w * hx)))
    return min(s, isnonneg(sgn(p.y - p.w * ly)), isnonpos(sgn(p.y - p.w * hy)))
end

function contains(f::Frame, p::Lifted, d::Point)
    a, b = place(f, d.z)
    return min(iszero3(sgn(p.x - p.w * a)), iszero3(sgn(p.y - p.w * b)))
end
@inline iszero3(s::Int8) = s == UNKNOWN ? MAYBE : (s == 0 ? YES : NO)

# `(p - a) · u` and `u × (p - a)`, both times `w`.
@inline along(p::Lifted, ax, ay, ux, uy) = p.x * ux + p.y * uy - p.w * (ax * ux + ay * uy)
@inline across(p::Lifted, ax, ay, ux, uy) = p.y * ux - p.x * uy - p.w * (ay * ux - ax * uy)

function contains(f::Frame, p::Lifted, s::Segment)
    ax, ay = place(f, s.a)
    bx, by = place(f, s.b)
    ux, uy = bx - ax, by - ay
    on = iszero3(sgn(across(p, ax, ay, ux, uy)))
    return min(on, isnonneg(sgn(along(p, ax, ay, ux, uy))), isnonpos(sgn(along(p, bx, by, ux, uy))))
end

@inline function contains(f::Frame, p::Lifted, s::Stadium)
    ax, ay = place(f, s.a)
    bx, by = place(f, s.b)
    ux, uy = bx - ax, by - ay
    # Two closed discs and a rectangle.
    ends = max(isnonpos(side(f, p, s.a, s.width)), isnonpos(side(f, p, s.b, s.width)))
    ends == YES && return YES
    beside = min(
        isnonneg(sgn(along(p, ax, ay, ux, uy))), isnonpos(sgn(along(p, bx, by, ux, uy)))
    )
    beside == NO && return ends
    U = square(ux) + square(uy)
    h = square(across(p, ax, ay, ux, uy)) - square(p.w) * (square_in(f, s.width) * U)
    return max(ends, min(beside, isnonpos(sgn(h))))
end

@inline function incone(p::Lifted, ax, ay, u, v, reflex::Bool)
    left = isnonneg(sgn(across(p, ax, ay, u[1], u[2])))
    right = isnonpos(sgn(across(p, ax, ay, v[1], v[2])))
    return reflex ? max(left, right) : min(left, right)
end

@inline function contains(f::Frame, p::Lifted, s::Sector)
    far = isnonpos(side(f, p, s.apex, s.outer))
    far == NO && return NO
    near = s.inner === nothing ? YES : isnonneg(side(f, p, s.apex, s.inner))
    ax, ay = place(f, s.apex)
    return min(far, near, incone(p, ax, ay, direction(f, s.u), direction(f, s.v), s.reflex))
end

@inline contains(f::Frame, p::Lifted, a::Annulus) = min(
    isnonpos(side(f, p, a.center, a.outer)), isnonneg(side(f, p, a.center, a.inner))
)

contains(f::Frame, p::Lifted, e::BernsteinEllipse) = isnonpos(ellipseform(f, p, e))

"Sign of the quadratic form of the ellipse: zero exactly on its boundary."
function ellipseform(f::Frame, p::Lifted, e::BernsteinEllipse)
    ax, ay = place(f, e.a)
    bx, by = place(f, e.b)
    hx, hy = bx - ax, by - ay
    # Twice the offset from the midpoint of the foci.
    px = twice(p.x) - p.w * (ax + bx)
    py = twice(p.y) - p.w * (ay + by)
    X = px * hx + py * hy
    Y = py * hx - px * hy
    ρ2 = square(constant(f, e.ρ))
    P, M = square(ρ2 + one_in(f)), square(ρ2 - one_in(f))
    L = square(hx) + square(hy)
    lhs = twice(twice(square(X) * M + square(Y) * P)) * ρ2
    return sgn(lhs - square(p.w) * (square(L) * P * M))
end

function contains(f::Frame, p::Lifted, u::UnionDomain)
    s = NO
    for part in u.parts
        s = max(s, contains(f, p, part)::Int8)
        s == YES && return YES
    end
    return s
end
function contains(f::Frame, p::Lifted, l::Polyline)
    s = NO
    for part in components(l)
        s = max(s, contains(f, p, part))
        s == YES && return YES
    end
    return s
end

# --- Membership of a number --------------------------------------------------

sizeof_domain(d::Union{Disc, ClosedDisc}) = d.radius
sizeof_domain(d::Union{Sector, Annulus}) = d.outer
sizeof_domain(d::Stadium) = d.width
sizeof_domain(d::Point{T}) where {T} = one(T)
sizeof_domain(d::Box) = max(gapof(d.x0, d.x1), gapof(d.y0, d.y1))
sizeof_domain(d::Union{Segment, BernsteinEllipse}) =
    max(gapof(real(d.a), real(d.b)), gapof(imag(d.a), imag(d.b)))
# Differences of `Float64` can overflow, and so can those of fixed-size rationals.
gapof(x::Float64, y::Float64) = min(abs(y - x), floatmax(Float64))
gapof(x::Real, y::Real) = abs(exact(y) - exact(x))
sizeof_domain(d::UnionDomain) = sizeof_domain(first(d.parts))
sizeof_domain(d::Polyline{T}) where {T} =
    length(d.vertices) == 1 ? one(T) : sizeof_domain(Segment(d.vertices[1], d.vertices[2]))

"""
    z in disc
    z in domain

Whether `z` lies in the open disc, or in the closed domain. The answer is exact
for the data as given, in every number type: floats are read as the binary
fractions they are.
"""
Base.in(z::Number, d::Disc{T}) where {T} = decide_as(T, z, d)
Base.in(z::Number, d::Domain{T}) where {T} = decide_as(T, z, d)

@inline decide_as(::Type{T}, z::Union{T, Complex{T}}, d) where {T} = decide_in(complex(z), d)
function decide_as(::Type{T}, z::Number, d) where {T}
    isfinite(z) || return false
    w = convert(Complex{T}, z)
    # Rounding `z` could move it across the boundary. An irrational constant has to be rounded.
    return w == z || real(z) isa AbstractIrrational ? decide_in(w, d) : exact_in(complex(z), d)
end

within(f, p, d::Disc) = isneg(side(f, p, d))
within(f, p, d::Domain) = contains(f, p, d)

@inline function decide_in(z::Complex, d)
    isfinite(z) || return false
    f = frame(Filtered(), z, sizeof_domain(d))
    s = within(f, origin(f), d)
    s == MAYBE || return s == YES
    return exact_in(z, d)
end
@noinline function exact_in(z::Complex, d)
    f = frame(Exact(), z, sizeof_domain(d))
    return within(f, origin(f), d) == YES
end
