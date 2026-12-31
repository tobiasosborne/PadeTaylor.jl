# Coordinates: the local parameter of a chart.

"""
    Coordinate

A map `z ↦ t` from (part of) the plane to the plane of a local parameter `t`,
holomorphic with nonvanishing derivative away from its singular points. The
interface:

* [`to_local`](@ref)`(φ, z)`, also written `φ(z)`;
* [`from_local`](@ref)`(φ, t)`, its inverse (a chosen branch if there are several);
* [`local_derivative`](@ref)`(φ, z)`, `dt/dz`;
* `ψ ∘ φ`, first `φ` then `ψ`, and `inv(φ)`;
* [`natural_domain`](@ref)`(φ)`, the region `|t| < 1` seen in the `z`-plane;
* [`depth`](@ref)`(φ, z) = |φ(z)|`, by which charts compete for a point.

A new kind of coordinate (`z = exp(ζ)`, `z - a = tᵖ`) adds a type with the first
three methods. `∘`, `inv` and `depth` then work; `natural_domain` is added where the
region has a name.

```jldoctest
julia> using PadeTaylor

julia> φ = Affine(1, 2);

julia> φ(2), from_local(φ, 0.5), depth(φ, 3)
(0.5 + 0.0im, 2.0 + 0.0im, 1.0)
```
"""
abstract type Coordinate end

(φ::Coordinate)(z::Number) = to_local(φ, z)

"""
    depth(coordinate, z)

`|t|` for the local parameter `t` of `z`: 0 at the centre of the chart, 1 at the edge
of its natural domain. For [`Affine`](@ref) this is the depth in its disc.
"""
depth(φ::Coordinate, z::Number) = abs(to_local(φ, z))

"""
    Affine(c, R)

The coordinate `t = (z - c)/R`. `R` is a positive number, or any nonzero complex number
if the parameter is also turned, as happens under the pull-back by `z ↦ λz + μ`.

```jldoctest
julia> using PadeTaylor

julia> natural_domain(Affine(1im, 3))
Disc(0.0 + 1.0im, 3.0)
```
"""
struct Affine{T <: Real, S <: Union{T, Complex{T}}} <: Coordinate
    center::Complex{T}
    scale::S
    function Affine(c::Number, R::Number)
        T = common(c, R)
        S = R isa Real ? T : Complex{T}
        center = converted(T, complex(c), "The centre of a coordinate")
        scale = R isa Real ? converted(T, R, "The scale of an affine coordinate") :
            converted(T, complex(R), "The scale of an affine coordinate")
        !iszero(scale) && (scale isa Complex || scale > 0) || throw(
            InvalidDomain("The scale of an affine coordinate must be positive or a nonzero complex number, got $R.")
        )
        return new{T, S}(center, scale)
    end
end

"""
    Inversion()

The coordinate `t = 1/z`, for charts at infinity. It is its own inverse and is singular
at `z = 0`. In the example, `φ` is the parameter `2/z`.

```jldoctest
julia> using PadeTaylor

julia> φ = Affine(0, 0.5) ∘ Inversion();

julia> φ(4im), 3 in natural_domain(φ), 1 in natural_domain(φ)
(0.0 - 0.5im, true, false)
```
"""
struct Inversion <: Coordinate end

"The coordinate `z ↦ outer(inner(z))`, made by `outer ∘ inner`."
struct Composed{O <: Coordinate, I <: Coordinate} <: Coordinate
    outer::O
    inner::I
end

"""
    to_local(φ, z)

The local parameter of the point `z`. Throws [`CoordinateSingularity`](@ref) where `φ` is
not defined.

```jldoctest
julia> using PadeTaylor

julia> to_local(Inversion(), 2im)
0.0 - 0.5im
```
"""
to_local(φ::Affine, z::Number) = (complex(z) - φ.center) / φ.scale
to_local(φ::Inversion, z::Number) =
    iszero(z) ? throw(CoordinateSingularity(φ, z)) : complex(inv(z))
to_local(φ::Composed, z::Number) = to_local(φ.outer, to_local(φ.inner, z))

"""
    from_local(φ, t)

The point with local parameter `t`.

```jldoctest
julia> using PadeTaylor

julia> from_local(Affine(1, 2), 1im)
1.0 + 2.0im
```
"""
from_local(φ::Affine, t::Number) = complex(φ.center + φ.scale * t)
from_local(φ::Inversion, t::Number) = to_local(φ, t)
from_local(φ::Composed, t::Number) = from_local(φ.inner, from_local(φ.outer, t))

"""
    local_derivative(φ, z)

The derivative `dt/dz` at `z`.

```jldoctest
julia> using PadeTaylor

julia> local_derivative(Inversion(), 1 + 1im)
-0.0 + 0.5im
```
"""
local_derivative(φ::Affine{T}, ::Number) where {T} = complex(one(T) / φ.scale)
local_derivative(φ::Inversion, z::Number) = -to_local(φ, z)^2
local_derivative(φ::Composed, z::Number) =
    local_derivative(φ.outer, to_local(φ.inner, z)) * local_derivative(φ.inner, z)

"The inverse of a coordinate, made by `inv` where it has no simpler form."
struct Inverse{C <: Coordinate} <: Coordinate
    coordinate::C
end
to_local(φ::Inverse, t::Number) = from_local(φ.coordinate, t)
from_local(φ::Inverse, z::Number) = to_local(φ.coordinate, z)
local_derivative(φ::Inverse, t::Number) = inv(local_derivative(φ.coordinate, from_local(φ.coordinate, t)))

Base.inv(φ::Coordinate) = Inverse(φ)
Base.inv(φ::Inverse) = φ.coordinate
Base.inv(φ::Inversion) = φ
Base.inv(φ::Composed) = inv(φ.inner) ∘ inv(φ.outer)
function Base.inv(φ::Affine)
    s = inv(φ.scale)
    return Affine(-φ.center * s, s)
end

Base.:∘(outer::Coordinate, inner::Coordinate) = Composed(outer, inner)
Base.:∘(outer::Composed, inner::Coordinate) = outer.outer ∘ (outer.inner ∘ inner)
Base.:∘(outer::Affine, inner::Affine) = affine_after(outer, inner)
Base.:∘(outer::Affine, inner::Composed{<:Affine}) = affine_after(outer, inner.outer) ∘ inner.inner
Base.:∘(::Inversion, ::Inversion) = Affine(0, 1)
function Base.:∘(outer::Inversion, inner::Composed{Inversion})
    return inner.inner
end
affine_after(outer::Affine, inner::Affine) =
    Affine(inner.center + inner.scale * outer.center, inner.scale * outer.scale)

Base.show(io::IO, φ::Affine) = print(io, "Affine(", φ.center, ", ", φ.scale, ")")
Base.show(io::IO, ::Inversion) = print(io, "Inversion()")
Base.show(io::IO, φ::Composed) = print(io, φ.outer, " ∘ ", φ.inner)
Base.show(io::IO, φ::Inverse) = print(io, "inv(", φ.coordinate, ")")

# --- Images of discs -------------------------------------------------------------

"""
    HalfPlane(normal, offset)

The open half plane `Re(conj(normal) z) > offset`: what a disc becomes under
[`Inversion`](@ref) when its circle passes through 0.

```jldoctest
julia> using PadeTaylor

julia> 1 in HalfPlane(1, 0.5), 0 in HalfPlane(1, 0.5)
(true, false)
```
"""
struct HalfPlane{T <: Real}
    normal::Complex{T}
    offset::T
    function HalfPlane(normal::Number, offset::Real)
        T = common(normal, offset)
        n = converted(T, complex(normal), "A normal")
        o = converted(T, offset, "An offset")
        iszero(n) && throw(InvalidDomain("The normal of a half plane must be nonzero."))
        return new{T}(n, o)
    end
end

"""
    DiscExterior(center, radius)

The open set `|z - c| > r`, a neighbourhood of infinity: what a disc around 0 becomes under
[`Inversion`](@ref).

```jldoctest
julia> using PadeTaylor

julia> 3 in DiscExterior(0, 2), 1 in DiscExterior(0, 2)
(true, false)
```
"""
struct DiscExterior{T <: Real, R <: Radius{T}}
    center::Complex{T}
    radius::R
    function DiscExterior(c::Number, r::Union{Real, Root})
        d = Disc(c, r)
        return new{numbertype(d), typeof(d.radius)}(d.center, d.radius)
    end
end

function Base.in(z::Number, h::HalfPlane)
    return isfinite(z) && dot2(exact(h.normal), exact(complex(z))) > exact(h.offset)
end
Base.in(z::Number, e::DiscExterior) = isfinite(z) && !(z in ClosedDisc(e.center, e.radius))
Base.show(io::IO, h::HalfPlane) = print(io, "HalfPlane(", h.normal, ", ", h.offset, ")")
Base.show(io::IO, e::DiscExterior) = print(io, "DiscExterior(", e.center, ", ", e.radius, ")")

"""
    preimage(φ, region)

The set of `z` with `φ(z)` in the region, where region and result are each an open
[`Disc`](@ref), a [`HalfPlane`](@ref) or a [`DiscExterior`](@ref). The formulas are rational, so
the result is exact for rational data. The preimage of a bounded region does not contain the
point where `φ` is singular; that of a neighbourhood of infinity does, as the point sent to
infinity.

Under `t = 1/z` the disc `|t - b| < r` becomes, with `m = |b|² - r²`: the disc with centre
`conj(b)/m` and radius `r/m` if `m > 0`; the half plane `Re(b z) > 1/2` if `m = 0`; the
exterior of the disc with centre `conj(b)/m` and radius `r/|m|` if `m < 0`.

```jldoctest
julia> using PadeTaylor

julia> preimage(Inversion(), Disc(2 // 1, 1 // 1))
Disc(2//3 + 0//1*im, 1//3)

julia> preimage(Inversion(), Disc(1 // 1, 1 // 1))
HalfPlane(1//1 + 0//1*im, 1//2)
```
"""
function preimage(φ::Affine, d::Disc)
    return Disc(from_local(φ, d.center), stretched(d.radius, φ.scale))
end
function preimage(::Inversion, d::Disc)
    b = d.center
    m = abs2(b) - radius2(d)
    m > 0 && return Disc(conj(b) / m, stretched(d.radius, inv(m)))
    iszero(m) && return HalfPlane(conj(b), one(m) / 2)
    return DiscExterior(conj(b) / m, stretched(d.radius, inv(m)))
end
function preimage(::Inversion, h::HalfPlane)
    n, o = conj(h.normal), h.offset
    iszero(o) && return HalfPlane(n, o)
    c, r = n / 2o, stretched(inv(2 * abs(o)), n)
    return o > 0 ? Disc(c, r) : DiscExterior(c, r)
end
function preimage(::Inversion, e::DiscExterior)
    b = e.center
    m = abs2(b) - radius2(e)
    iszero(m) && return HalfPlane(-conj(b), -one(m) / 2)
    c, r = conj(b) / m, stretched(e.radius, inv(m))
    return m > 0 ? DiscExterior(c, r) : Disc(c, r)
end
preimage(φ::Composed, region) = preimage(φ.inner, preimage(φ.outer, region))
# Re(conj(n) t) > o with t = (z - c)/R, multiplied by |R|².
function preimage(φ::Affine, h::HalfPlane)
    n = h.normal * φ.scale
    return HalfPlane(n, h.offset * abs2(φ.scale) + dot2(n, φ.center))
end
preimage(φ::Affine, e::DiscExterior) =
    DiscExterior(from_local(φ, e.center), stretched(e.radius, φ.scale))

stretched(r::Real, s::Real) = r * abs(s)
stretched(r::Real, s::Complex{<:AbstractFloat}) = r * abs(s)
stretched(r::Real, s::Complex) = Root(r^2 * abs2(s)) # |s| may be irrational
stretched(r::Root, s::Number) = Root(r.square * abs2(s))

"""
    natural_domain(φ)

The region `|φ(z)| < 1` of the `z`-plane, the natural disc of a chart with this coordinate.

```jldoctest
julia> using PadeTaylor

julia> natural_domain(Affine(0.25, 0.25) ∘ Inversion())
HalfPlane(0.25 - 0.0im, 0.5)
```
"""
natural_domain(φ::Coordinate) = preimage(φ, unitdisc(φ))
unitdisc(φ::Affine{T}) where {T} = Disc(zero(Complex{T}), one(T))
unitdisc(φ::Composed) = unitdisc(φ.outer)
unitdisc(::Coordinate) = Disc(0, 1)
