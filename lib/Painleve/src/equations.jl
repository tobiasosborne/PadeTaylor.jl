# The six equations, in the forms of DLMF 32.2, and the coordinates in which
# their solutions are meromorphic.

"""
The independent variable of an equation. `position(c, ζ)` is the point `z` of the
original equation and `speed(c, z)` is `dz/dζ` as a function of `z`.
"""
abstract type Coordinate end

"`z` itself."
struct Direct <: Coordinate end
"`z = -ζ`. In it Painlevé I is `u″ = 6u² - ζ`, the form in which its special solutions are usually given."
struct Reflected <: Coordinate end
"`z = exp(ζ)`: opens the fixed singularities `0` and `∞`."
struct Exponential <: Coordinate end
"""
`z = 1/(1 + exp(-ζ))`: opens the fixed singularities `0` and `1`, which go to
`ζ = -∞` and `ζ = +∞`. The point `z = ∞` is left at `ζ = iπ(2k+1)`.
"""
struct Logistic <: Coordinate end

Base.position(::Direct, ζ) = ζ
Base.position(::Reflected, ζ) = -ζ
Base.position(::Exponential, ζ) = exp(ζ)
Base.position(::Logistic, ζ) = inv(1 + exp(-ζ))
"""
    speed(c, z)

`dz/dζ` at `z` for the coordinate `ζ` of `c`.
"""
speed(::Direct, z) = one(z)
speed(::Reflected, z) = -one(z)
speed(::Exponential, z) = z
speed(::Logistic, z) = z * (1 - z)
include("modular.jl")
"The coordinate of a point `z`, on the principal sheet."
locate(::Direct, z) = z
locate(::Reflected, z) = -z
locate(::Exponential, z) = log(z)
locate(::Logistic, z) = log(z / (1 - z))

"""
    Equation{K}

The `K`-th Painlevé equation with its parameters and its coordinate. Build one
with [`PI`](@ref) to [`PVI`](@ref) and pass it to `ODE` for the core. Parameters
may be any numbers, and are rounded once, to the precision of the jet, if they are
integers or rationals.
"""
struct Equation{K, C <: Coordinate, P <: Tuple}
    parameters::P
    coordinate::C
    function Equation{K}(p::Tuple{Vararg{Number}}, c::Coordinate = Direct()) where {K}
        length(p) == (0, 1, 4, 2, 4, 4)[K] || throw(ArgumentError("Painlevé $(label(K)) has $((0, 1, 4, 2, 4, 4)[K]) parameters, got $(length(p))."))
        c isa allowed(Val(K)) || throw(ArgumentError("Painlevé $(label(K)) has no form in the coordinate $c."))
        return new{K, typeof(c), typeof(p)}(p, c)
    end
end
allowed(::Union{Val{2}, Val{4}}) = Direct
allowed(::Val{1}) = Union{Direct, Reflected}
allowed(::Union{Val{3}, Val{5}}) = Union{Direct, Exponential}
allowed(::Val{6}) = Union{Direct, Exponential, Logistic, Modular}

"`PI()`: `u″ = 6u² + z`. With `coordinate = Reflected()`, `u″ = 6u² - z`."
PI(; coordinate = Direct()) = Equation{1}((), coordinate)
"`PII(α)`: `u″ = 2u³ + z u + α`."
PII(α) = Equation{2}((α,))
"""
    PIII(α, β, γ, δ; coordinate = Direct())

`u″ = u′²/u - u′/z + (α u² + β)/z + γ u³ + δ/u`. Solutions are meromorphic in
`ζ` for `coordinate = Exponential()`, `z = exp(ζ)`.
"""
PIII(α, β, γ, δ; coordinate = Direct()) = Equation{3}((α, β, γ, δ), coordinate)
"`PIV(α, β)`: `u″ = u′²/(2u) + 3u³/2 + 4z u² + 2(z² - α) u + β/u`."
PIV(α, β) = Equation{4}((α, β))
"""
    PV(α, β, γ, δ; coordinate = Direct())

`u″ = (1/(2u) + 1/(u-1)) u′² - u′/z + (u-1)²/z² (α u + β/u) + γ u/z + δ u(u+1)/(u-1)`.
Solutions are meromorphic in `ζ` for `coordinate = Exponential()`, `z = exp(ζ)`.
"""
PV(α, β, γ, δ; coordinate = Direct()) = Equation{5}((α, β, γ, δ), coordinate)
"""
    PVI(α, β, γ, δ; coordinate = Direct())

`u″ = ½(1/u + 1/(u-1) + 1/(u-z)) u′² - (1/z + 1/(z-1) + 1/(u-z)) u′
+ u(u-1)(u-z)/(z²(z-1)²) (α + β z/u² + γ (z-1)/(u-1)² + δ z(z-1)/(u-z)²)`.

`coordinate = Exponential()` opens 0 and ∞ and leaves `z = 1` at `ζ = 2πik`.
`coordinate = Logistic()` opens 0 and 1 and leaves `z = ∞` at `ζ = iπ(2k+1)`.
`coordinate = Modular()` opens all three.
"""
PVI(α, β, γ, δ; coordinate = Direct()) = Equation{6}((α, β, γ, δ), coordinate)

"""
    parameters(e::Equation)

The parameters of the equation in the order of the DLMF, such as `(α, β, γ, δ)` for P VI.
"""
parameters(e::Equation) = e.parameters
"""
    coordinate(e::Equation)

The coordinate in which the equation is solved: [`Direct`](@ref) is `z` itself.
"""
coordinate(e::Equation) = e.coordinate
"""
    label(e::Equation)

The number of the equation as it is written, `"I"` to `"VI"`.
"""
label(::Equation{K}) where {K} = label(K)
label(K::Integer) = ("I", "II", "III", "IV", "V", "VI")[K]
Base.:(==)(a::Equation{K,C}, b::Equation{L,D}) where {K,C,L,D} =
    K === L && C === D && a.parameters == b.parameters
Base.hash(e::Equation{K, C}, h::UInt) where {K, C} = hash(e.parameters, hash((K, C), h))
Base.isapprox(a::Equation{K, C}, b::Equation{K, C}; kw...) where {K, C} = all(isapprox(x, y; kw...) for (x, y) in zip(a.parameters, b.parameters))
function Base.show(io::IO, e::Equation{K}) where {K}
    print(io, "P", label(K), "(", join(e.parameters, ", "), ")")
    return e.coordinate isa Direct || print(io, " in ", e.coordinate)
end

"The same equation in another coordinate."
incoordinate(e::Equation{K}, c::Coordinate) where {K} = Equation{K}(e.parameters, c)

"""
    transport(state, ζ, from => to)

The coordinate and the state of the same solution in another coordinate:
`(ζ′, (u, du/dζ′))`. The logarithm in the new coordinate is the principal one.
"""
function transport(state, ζ, (from, to)::Pair{<:Coordinate, <:Coordinate})
    u, v = state
    z = position(from, ζ)
    ζ′ = locate(to, z)
    return ζ′, (u, v * speed_at(to, ζ′) / speed_at(from, ζ))
end

"The second derivative of `u` in the coordinate `ζ` of the equation."
(e::Equation)(ζ, u, v) = force(e, position(e.coordinate, ζ), u, v)

force(::Equation{1}, z, u, v) = 6u^2 + z
force(e::Equation{2}, z, u, v) = 2u^3 + z * u + e.parameters[1]
force(e::Equation{4}, z, u, v) = ((α, β) = e.parameters; (v^2 / 2 + β) / u + u * (3u^2 / 2 + 4z * u + 2 * (z^2 - α)))
function force(e::Equation{3, Direct}, z, u, v)
    α, β, γ, δ = e.parameters
    return (v^2 + δ) / u + (α * u^2 + β - v) / z + γ * u^3
end
# With v = du/dζ = z u′ the terms in u′/z cancel.
function force(e::Equation{3, Exponential}, z, u, v)
    α, β, γ, δ = e.parameters
    return (v^2 + δ * z^2) / u + z * (α * u^2 + β + γ * z * u^3)
end
function force(e::Equation{5, Direct}, z, u, v)
    α, β, γ, δ = e.parameters
    return (1 / (2u) + 1 / (u - 1)) * v^2 - v / z + ((u - 1) / z)^2 * (α * u + β / u) + γ * u / z + δ * u * (u + 1) / (u - 1)
end
function force(e::Equation{5, Exponential}, z, u, v)
    α, β, γ, δ = e.parameters
    return (1 / (2u) + 1 / (u - 1)) * v^2 + (u - 1)^2 * (α * u + β / u) + γ * z * u + δ * z^2 * u * (u + 1) / (u - 1)
end
# u(u-1)(u-z) (α + β z/u² + γ (z-1)/(u-1)² + δ z(z-1)/(u-z)²)
function pull(e::Equation{6}, z, u)
    α, β, γ, δ = e.parameters
    a, b, c = u, u - 1, u - z
    return α * a * b * c + β * z * b * c / a + γ * (z - 1) * a * c / b + δ * z * (z - 1) * a * b / c
end
kinetic(z, u, v) = (1 / u + 1 / (u - 1) + 1 / (u - z)) * v^2 / 2
force(e::Equation{6, Direct}, z, u, v) =
    kinetic(z, u, v) - (1 / z + 1 / (z - 1) + 1 / (u - z)) * v + pull(e, z, u) / (z * (z - 1))^2
force(e::Equation{6, Exponential}, z, u, v) =
    kinetic(z, u, v) - (z / (z - 1) + z / (u - z)) * v + pull(e, z, u) / (z - 1)^2
force(e::Equation{6, Logistic}, z, u, v) = kinetic(z, u, v) - z * (1 - z) / (u - z) * v + pull(e, z, u)

"Painlevé VI in the coordinate `τ`, where no fixed singularity is left at a finite place."
function modular_force(e::Equation{6, Modular}, u, v, w)
    A, B, E = w
    W = A + B
    z = A / W
    r = im * (π * A) * B / W # dz/dτ
    return kinetic(z, u, v) - (r / (u - z) - im * (π * (E + A - B) / 3)) * v - (π * W)^2 * pull(e, z, u)
end
PadeTaylor.ODE(e::Equation{6, Modular}) =
    ODE(Driven((τ, u, v, w) -> modular_force(e, u, v, w), modular_flow, modular_forms, 3); order = 2)

"The core's problem: a second-order `ODE` in the coordinate of the equation."
PadeTaylor.ODE(e::Equation) = ODE(e; order = 2)

"""
    residual(equation, u, ζ)

`u″ - f(ζ, u, u′)` for a series `u` in `t`, where `ζ` is the series of the
coordinate, `centre + scale t`. It vanishes to the last order if and only if `u`
is a solution.
"""
function residual(e::Equation, u::Series, ζ::Series)
    R = ζ[1]
    du = derivative(u) / R
    return derivative(du) / R - e(ζ, u, du)
end
residual(e::Equation, u::Series, centre::Number, scale::Number) = residual(e, u, variable(eltype(u), centre, scale, order(u)))

"The series `centre + scale t` to order `n`."
function variable(::Type{T}, centre, scale, n) where {T}
    v = zeros(T, n + 1)
    v[1] = centre
    n > 0 && (v[2] = scale)
    return Series(v)
end
