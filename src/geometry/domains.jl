"""
    Domain{T}

A closed set of the plane described by numbers of type `T`: something a cover
can be asked to cover. Domains are closed and the discs of a cover are open, so
a point where only boundary circles pass is not covered.

`z in domain` is decided exactly for the given data, in every number type.

```jldoctest
julia> using PadeTaylor

julia> Box(-1, 1, -1, 1) isa Domain{Float64}
true
```
"""
abstract type Domain{T <: Real} end

# Integers mean Float64 data; everything else is taken as it is.
_real(::Type{T}) where {T <: Integer} = Float64
_real(::Type{T}) where {T <: Real} = T
_real(::Type{Complex{T}}) where {T} = _real(T)
_real(::Type{Root{T}}) where {T} = _real(T)
common(xs...) = promote_type(map(x -> _real(typeof(x)), xs)...)

function finite(z, what)
    isfinite(z) || throw(InvalidDomain("$what must be finite, got $z."))
    return z
end
# Tests come after the conversion to the number type of the domain: rounding can make ends equal.
converted(::Type{T}, z::Number, what) where {T} = finite(convert(Complex{T}, z), what)
converted(::Type{T}, x::Real, what) where {T} = finite(convert(T, x), what)
function positive(::Type{T}, r::Real, what) where {T}
    s = convert(T, r)
    isfinite(s) && s > 0 || throw(InvalidDomain("$what must be positive and finite, got $r."))
    return s
end
positive(::Type{T}, r::Root, what) where {T} = Root(positive(T, r.square, what))

"""
    Disc(center, radius)

The **open** disc `|z - c| < r`, a member of a cover. The radius is a number or a
[`Root`](@ref). Its closure, for use as a target, is [`ClosedDisc`](@ref).

```jldoctest
julia> using PadeTaylor

julia> d = Disc(1 + 1im, 2);

julia> 1 + 2im in d, 1 + 3im in d
(true, false)
```
"""
struct Disc{T <: Real, R <: Radius{T}}
    center::Complex{T}
    radius::R
    function Disc(c::Number, r::Union{Real, Root})
        T = common(c, r)
        center = converted(T, complex(c), "The centre of a disc")
        radius = positive(T, r, "The radius of a disc")
        return new{T, typeof(radius)}(center, radius)
    end
end

"""
    ClosedDisc(center, radius)

The closed disc `|z - c| ≤ r` as a target.

```jldoctest
julia> using PadeTaylor

julia> 2im in ClosedDisc(0, 2), iscovered(ClosedDisc(0, 2), [Disc(0, 2)])
(true, false)
```
"""
struct ClosedDisc{T <: Real, R <: Radius{T}} <: Domain{T}
    center::Complex{T}
    radius::R
    function ClosedDisc(c::Number, r::Union{Real, Root})
        d = Disc(c, r)
        return new{numbertype(d), typeof(d.radius)}(d.center, d.radius)
    end
end

"""
    Point(z)

A single point as a target.

```jldoctest
julia> using PadeTaylor

julia> iscovered(Point(0.5), [Disc(0.0, 1.0)])
true
```
"""
struct Point{T <: Real} <: Domain{T}
    z::Complex{T}
    Point(z::Number) = (T = common(z); new{T}(converted(T, complex(z), "A point")))
end

"""
    Segment(a, b)

The segment between two different points.

```jldoctest
julia> using PadeTaylor

julia> 0.25 in Segment(0, 1), 0.25im in Segment(0, 1)
(true, false)
```
"""
struct Segment{T <: Real} <: Domain{T}
    a::Complex{T}
    b::Complex{T}
    function Segment(a::Number, b::Number)
        T = common(a, b)
        A, B = (converted(T, complex(z), "The end of a segment") for z in (a, b))
        A == B && throw(InvalidDomain("The ends of a segment must differ. Use Point($A)."))
        return new{T}(A, B)
    end
end

"""
    Box(x₀, x₁, y₀, y₁)
    Box(lowerleft, upperright)

The box `[x₀, x₁] × [y₀, y₁]`.

```jldoctest
julia> using PadeTaylor

julia> Box(-1 - 1im, 1 + 2im)
Box(-1.0 .. 1.0, -1.0 .. 2.0)
```
"""
struct Box{T <: Real} <: Domain{T}
    x0::T
    x1::T
    y0::T
    y1::T
    function Box(x0::Real, x1::Real, y0::Real, y1::Real)
        T = common(x0, x1, y0, y1)
        x0, x1, y0, y1 = map(x -> converted(T, x, "The side of a box"), (x0, x1, y0, y1))
        x0 < x1 && y0 < y1 || throw(
            InvalidDomain(
                "A box needs x₀ < x₁ and y₀ < y₁, got [$x0, $x1] × [$y0, $y1]. " *
                    "Use Segment or Point for a degenerate box."
            )
        )
        return new{T}(x0, x1, y0, y1)
    end
end
Box(lo::Number, hi::Number) = Box(real(lo), real(hi), imag(lo), imag(hi))

"""
    Sector(apex, r₀, r₁, u, v)

Points at distance `r₀` to `r₁` from the apex whose direction lies on the way
counterclockwise from `u` to `v`. The directions are complex numbers of any
length; the opening may exceed `π` but must be less than a full turn (use
[`Annulus`](@ref) or [`ClosedDisc`](@ref) for that). `r₀ = 0` includes the apex. Radii
may be [`Root`](@ref)s.

Directions rather than angles are the data, because the membership test is then
rational. [`sector`](@ref) takes angles.

```jldoctest
julia> using PadeTaylor

julia> s = Sector(0, 1, 2, 1, -1im);

julia> 1.5im in s, 1 - 1im in s
(true, false)
```
"""
struct Sector{T <: Real, R <: Radius{T}} <: Domain{T}
    apex::Complex{T}
    inner::Union{Nothing, R}
    outer::R
    u::Complex{T}
    v::Complex{T}
    reflex::Bool
    function Sector(c::Number, r0::Union{Real, Root}, r1::Union{Real, Root}, u::Number, v::Number)
        T = common(c, r0, r1, u, v)
        outer = positive(T, r1, "The outer radius of a sector")
        inner = r0 isa Real && iszero(r0) ? nothing : positive(T, r0, "The inner radius of a sector")
        checkradii(inner, outer)
        U, V = converted(T, complex(u), "A direction"), converted(T, complex(v), "A direction")
        (iszero(U) || iszero(V)) && throw(InvalidDomain("The directions of a sector must be nonzero."))
        eu, ev = exact(U), exact(V)
        s = sign(cross(eu, ev))
        s == 0 && dot2(eu, ev) > 0 && throw(
            InvalidDomain(
                "The two directions of a sector coincide. Use Annulus or ClosedDisc for a full " *
                    "turn and Segment for a ray."
            )
        )
        return new{T, typeof(outer)}(converted(T, complex(c), "The apex of a sector"), inner, outer, U, V, s < 0)
    end
end

function checkradii(inner, outer)
    inner === nothing || exactsquare(inner) < exactsquare(outer) || throw(
        InvalidDomain("The inner radius $inner must be smaller than the outer radius $outer.")
    )
    return
end

"""
    sector(apex, r₀, r₁, α, β)

The [`Sector`](@ref) between the angles `α` and `β`, `α < β < α + 2π`. Its
directions are `cis(α)` and `cis(β)` as rounded in the number type used.

```jldoctest
julia> using PadeTaylor

julia> 1im in sector(0, 0, 2, 0, π)
true
```
"""
function sector(c::Number, r0, r1, α::Real, β::Real)
    0 < β - α < 2 * oftype(float(β - α), π) || throw(
        InvalidDomain("A sector needs α < β < α + 2π, got α = $α, β = $β.")
    )
    return Sector(c, r0, r1, cis(float(α)), cis(float(β)))
end

"""
    Annulus(center, r₀, r₁)

Points at distance `r₀` to `r₁` from the centre, `0 < r₀ < r₁`.

```jldoctest
julia> using PadeTaylor

julia> 0 in Annulus(0, 1, 2), 1.5 in Annulus(0, 1, 2)
(false, true)
```
"""
struct Annulus{T <: Real, R <: Radius{T}} <: Domain{T}
    center::Complex{T}
    inner::R
    outer::R
    function Annulus(c::Number, r0::Union{Real, Root}, r1::Union{Real, Root})
        T = common(c, r0, r1)
        inner = positive(T, r0, "The inner radius of an annulus")
        outer = positive(T, r1, "The outer radius of an annulus")
        checkradii(inner, outer)
        return new{T, typeof(outer)}(converted(T, complex(c), "The centre of an annulus"), inner, outer)
    end
end

"""
    Stadium(a, b, w)

Points within `w` of the segment from `a` to `b`. The half width `w` may be a
[`Root`](@ref). See [`neighbourhood`](@ref) for polylines.

```jldoctest
julia> using PadeTaylor

julia> s = Stadium(0, 4, 1);

julia> 2 + 1im in s, 5 in s, 5 + 1im in s
(true, true, false)
```
"""
struct Stadium{T <: Real, R <: Radius{T}} <: Domain{T}
    a::Complex{T}
    b::Complex{T}
    width::R
    function Stadium(a::Number, b::Number, w::Union{Real, Root})
        T = common(a, b, w)
        A, B = (converted(T, complex(z), "The end of a stadium") for z in (a, b))
        A == B && throw(InvalidDomain("The ends of a stadium must differ. Use ClosedDisc($A, $w)."))
        width = positive(T, w, "The half width of a stadium")
        return new{T, typeof(width)}(A, B, width)
    end
end

"""
    BernsteinEllipse(a, b, ρ)

The closed ellipse with foci `a` and `b` and Bernstein parameter `ρ > 1`: the
image of `|w| ≤ ρ` under `w ↦ (w + 1/w)/2`, carried from `[-1, 1]` to `[a, b]`.

```jldoctest
julia> using PadeTaylor

julia> E = BernsteinEllipse(-1, 1, 2);

julia> 1.25 in E, 0.75im in E, 0.8im in E
(true, true, false)
```
"""
struct BernsteinEllipse{T <: Real} <: Domain{T}
    a::Complex{T}
    b::Complex{T}
    ρ::T
    function BernsteinEllipse(a::Number, b::Number, ρ::Real)
        T = common(a, b, ρ)
        A, B, P = converted(T, complex(a), "A focus"), converted(T, complex(b), "A focus"), convert(T, ρ)
        A == B && throw(InvalidDomain("The foci of a Bernstein ellipse must differ. Use ClosedDisc."))
        isfinite(P) && P > 1 || throw(
            InvalidDomain("The Bernstein parameter must be finite and exceed 1, got $P. Use Segment for ρ = 1.")
        )
        return new{T}(A, B, P)
    end
end

"""
    UnionDomain(parts)

The union of finitely many domains. It is covered when every part is.

```jldoctest
julia> using PadeTaylor

julia> U = UnionDomain([Point(0), Point(3)]);

julia> 3 in U, 1 in U
(true, false)
```
"""
struct UnionDomain{T <: Real, P <: Domain{T}} <: Domain{T}
    parts::Vector{P}
end
UnionDomain(parts::AbstractVector{P}) where {T, P <: Domain{T}} = UnionDomain{T, P}(parts)
function UnionDomain(parts::AbstractVector)
    all(p -> p isa Domain, parts) && !isempty(parts) || throw(
        InvalidDomain("UnionDomain needs a nonempty vector of domains with one number type.")
    )
    T = numbertype(first(parts))
    all(p -> p isa Domain{T}, parts) || throw(
        InvalidDomain("The parts of a union must share one number type; convert them to $T.")
    )
    return UnionDomain{T, Domain{T}}(parts)
end

"""
    Polyline(vertices)

The path through the given points. Repeated consecutive points are dropped.

```jldoctest
julia> using PadeTaylor

julia> 1 + 0.5im in Polyline([0, 1, 1 + 1im])
true
```
"""
struct Polyline{T <: Real} <: Domain{T}
    vertices::Vector{Complex{T}}
    function Polyline(zs::AbstractVector{<:Number})
        isempty(zs) && throw(InvalidDomain("A polyline needs at least one point."))
        T = _real(eltype(zs))
        out = Complex{T}[]
        for z in zs
            w = converted(T, complex(z), "A vertex of a polyline")
            (isempty(out) || out[end] != w) && push!(out, w)
        end
        return new{T}(out)
    end
end

numbertype(::Domain{T}) where {T} = T
numbertype(::Disc{T}) where {T} = T

"""
    neighbourhood(domain, w)

The closed set of points within `w` of a [`Point`](@ref), [`Segment`](@ref) or
[`Polyline`](@ref).

```jldoctest
julia> using PadeTaylor

julia> N = neighbourhood(Polyline([0, 4, 4 + 4im]), 1);

julia> 5 + 2im in N, 2 + 2im in N
(true, false)
```
"""
neighbourhood(p::Point, w) = ClosedDisc(p.z, w)
neighbourhood(s::Segment, w) = Stadium(s.a, s.b, w)
function neighbourhood(p::Polyline, w)
    length(p.vertices) == 1 && return ClosedDisc(p.vertices[1], w)
    return UnionDomain([neighbourhood(s, w) for s in components(p)])
end

"""
    components(domain)

The connected pieces a cover test treats one by one.

```jldoctest
julia> using PadeTaylor

julia> components(Polyline([0, 1, 1im]))
2-element Vector{Segment{Float64}}:
 Segment(0.0 + 0.0im, 1.0 + 0.0im)
 Segment(1.0 + 0.0im, 0.0 + 1.0im)
```
"""
components(d::Domain) = [d]
function components(d::UnionDomain)
    any(p -> p isa Union{UnionDomain, Polyline}, d.parts) || return d.parts
    pieces = reduce(vcat, map(components, d.parts))
    E = eltype(d.parts)
    return isconcretetype(E) ? identity.(pieces) : convert(Vector{E}, pieces)
end
function components(p::Polyline)
    v = p.vertices
    length(v) == 1 && return [Point(v[1])]
    return [Segment(v[i], v[i + 1]) for i in 1:(length(v) - 1)]
end

Base.:(==)(a::D, b::D) where {D <: Union{Domain, Disc}} =
    all(f -> getfield(a, f) == getfield(b, f), fieldnames(D))
Base.hash(d::Union{Domain, Disc}, h::UInt) =
    foldl((h, f) -> hash(getfield(d, f), h), fieldnames(typeof(d)); init = hash(nameof(typeof(d)), h))

Base.show(io::IO, d::Disc) = print(io, "Disc(", d.center, ", ", d.radius, ")")
Base.show(io::IO, d::ClosedDisc) = print(io, "ClosedDisc(", d.center, ", ", d.radius, ")")
Base.show(io::IO, p::Point) = print(io, "Point(", p.z, ")")
Base.show(io::IO, s::Segment) = print(io, "Segment(", s.a, ", ", s.b, ")")
Base.show(io::IO, b::Box) = print(io, "Box(", b.x0, " .. ", b.x1, ", ", b.y0, " .. ", b.y1, ")")
function Base.show(io::IO, s::Sector)
    inner = s.inner === nothing ? 0 : s.inner
    return print(io, "Sector(", s.apex, ", ", inner, ", ", s.outer, ", ", s.u, ", ", s.v, ")")
end
Base.show(io::IO, a::Annulus) = print(io, "Annulus(", a.center, ", ", a.inner, ", ", a.outer, ")")
Base.show(io::IO, s::Stadium) = print(io, "Stadium(", s.a, ", ", s.b, ", ", s.width, ")")
Base.show(io::IO, e::BernsteinEllipse) = print(io, "BernsteinEllipse(", e.a, ", ", e.b, ", ", e.ρ, ")")
Base.show(io::IO, u::UnionDomain) = print(io, "UnionDomain(", length(u.parts), " parts)")
Base.show(io::IO, p::Polyline) = print(io, "Polyline(", length(p.vertices), " vertices)")

# Plane vectors as complex numbers.
@inline cross(u::Complex, z::Complex) = real(u) * imag(z) - imag(u) * real(z)
@inline dot2(u::Complex, z::Complex) = real(u) * real(z) + imag(u) * imag(z)
exact(z::Complex) = complex(exact(real(z)), exact(imag(z)))
