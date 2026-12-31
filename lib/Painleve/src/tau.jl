# Every equation is a Hamiltonian system in canonical variables (q, p), with a
# Hamiltonian that is polynomial in them. The parameters that matter there are the
# simple roots a₀, a₁, … of an affine Weyl group, in which the parameters of the
# equation are quadratic. The Hamiltonian along a solution is (log τ)′.
#
# The Hamiltonians are those of Okamoto in the normalisation of Kajiwara, Noumi and
# Yamada, "Geometric aspects of Painlevé equations", J. Phys. A 50 (2017), except
# that P III and P V keep their scales. Every formula below is checked in
# test/tau.jl in rational arithmetic: the canonical flow against the equation, and
# the σ-form against the density.

export Roots, roots, scales, canonical, physical, density

"""
    Roots(equation; signs)
    Roots{K}(free; scale, coordinate)

The parameters of an equation as simple roots `a₀, a₁, …`, with the scales that
the canonical variables need. A Bäcklund transformation acts linearly on them.

| `K` | roots | scales | equation |
|---|---|---|---|
| `:I` | none | none | |
| `:II` | `a₀ + a₁ = 1` | none | `α = a₁ - 1/2` |
| `:III` | `a₀ + a₁ = 1`, `b₀ + b₁ = 1` | `μ, ν` | `α = 4μ(a₁ - b₁)`, `β = 4ν(1 - a₁ - b₁)`, `γ = 4μ²`, `δ = -4ν²` |
| `:IIID7` | `a₀ + a₁ = 1` | `μ, ν` | `α = -8μ`, `β = 4ν(1 - a₁)`, `γ = 0`, `δ = -4ν²` |
| `:IIID8` | none | `μ, ν` | `α = 4μ`, `β = -4ν`, `γ = δ = 0` |
| `:IV` | `a₀ + a₁ + a₂ = 2` | none | `α = (a₀ - a₂)/2`, `β = -a₁²/2` |
| `:V` | `a₀ + a₁ + a₂ + a₃ = 1` | `k` | `α = a₁²/2`, `β = -a₃²/2`, `γ = k(a₀ - a₂)`, `δ = -k²/2` |
| `:VI` | `a₀ + a₁ + 2a₂ + a₃ + a₄ = 1` | none | `α = a₁²/2`, `β = -a₄²/2`, `γ = a₃²/2`, `δ = (1 - a₀²)/2` |

`free` holds the roots without `a₀` (and without `b₀`). From an equation the
square roots are taken exactly where they are rational, and `signs` flips them,
in the order in which they appear in the table.

```julia
r = Roots(PIV(1, -2))
Equation(r) == PIV(1, -2)
```
"""
struct Roots{K, N, M, T <: Number, C <: Coordinate}
    a::NTuple{N, T}
    scale::NTuple{M, T}
    coordinate::C
end
function Roots{K}(a::Tuple, scale::Tuple, c::Coordinate) where {K}
    T = promote_type(Int, map(typeof, a)..., map(typeof, scale)...)
    return Roots{K, length(a), length(scale), T, typeof(c)}(map(T, a), map(T, scale), c)
end
function Roots{K}(free::Tuple = (); scale::Tuple = unitscale(Val(K)), coordinate::Coordinate = Direct()) where {K}
    length(free) == freeroots(Val(K)) || throw(ArgumentError("The root system $K has $(freeroots(Val(K))) free roots, got $(length(free))."))
    return Roots{K}(complete(Val(K), free), scale, coordinate)
end
freeroots(::Union{Val{:I}, Val{:IIID8}}) = 0
freeroots(::Union{Val{:II}, Val{:IIID7}}) = 1
freeroots(::Union{Val{:III}, Val{:IV}}) = 2
freeroots(::Val{:V}) = 3
freeroots(::Val{:VI}) = 4
unitscale(::Val) = ()
unitscale(::Union{Val{:III}, Val{:IIID7}, Val{:IIID8}}) = (1, 1)
unitscale(::Val{:V}) = (1,)
complete(::Union{Val{:I}, Val{:IIID8}}, ::Tuple{}) = ()
complete(::Union{Val{:II}, Val{:IIID7}}, (a1,)) = (1 - a1, a1)
complete(::Val{:III}, (a1, b1)) = (1 - a1, a1, 1 - b1, b1)
complete(::Val{:IV}, (a1, a2)) = (2 - a1 - a2, a1, a2)
complete(::Val{:V}, (a1, a2, a3)) = (1 - a1 - a2 - a3, a1, a2, a3)
complete(::Val{:VI}, (a1, a2, a3, a4)) = (1 - a1 - 2a2 - a3 - a4, a1, a2, a3, a4)

roots(r::Roots) = r.a
scales(r::Roots) = r.scale
coordinate(r::Roots) = r.coordinate
kind(::Roots{K}) where {K} = K
Base.:(==)(r::Roots, s::Roots) = kind(r) === kind(s) && r.a == s.a && r.scale == s.scale && r.coordinate === s.coordinate
Base.hash(r::Roots, h::UInt) = hash(r.a, hash(r.scale, hash(kind(r), h)))
Base.isapprox(r::Roots, s::Roots; kw...) = kind(r) === kind(s) && r.coordinate === s.coordinate &&
    all(isapprox(x, y; kw...) for (x, y) in zip((r.a..., r.scale...), (s.a..., s.scale...)))
function Base.show(io::IO, r::Roots)
    print(io, "Roots{:", kind(r), "}(", join(r.a, ", "), isempty(r.scale) ? "" : "; scale " * join(r.scale, ", "), ")")
    return r.coordinate isa Direct || print(io, " in ", r.coordinate)
end

# Exact where the root is rational, real where it can be.
squareroot(x::Complex) = iszero(imag(x)) ? squareroot(real(x)) : sqrt(x)
squareroot(x::Integer) = squareroot(x // 1)
squareroot(x::AbstractFloat) = x < 0 ? sqrt(complex(x)) : sqrt(x)
function squareroot(x::Rational)
    x < 0 && return complex(zero(squareroot(-x)), squareroot(-x))
    n, d = isqrt(numerator(x)), isqrt(denominator(x))
    return n^2 == numerator(x) && d^2 == denominator(x) ? n // d : sqrt(float(x))
end
halved(x::Number) = x / 2
halved(x::Union{Integer, Complex{<:Integer}}) = x // 2
quotient(x, y) = x / y
quotient(x::Union{Integer, Complex{<:Integer}}, y::Union{Integer, Complex{<:Integer}}) = x // y

Roots(::Equation{1}) = Roots{:I}()
Roots(e::Equation{2}) = Roots{:II}((e.parameters[1] + 1 // 2,))
function Roots(e::Equation{3}; signs = (1, 1))
    α, β, γ, δ = e.parameters
    c = e.coordinate
    if !iszero(γ) && !iszero(δ)
        μ, ν = signs[1] * halved(squareroot(γ)), signs[2] * halved(squareroot(-δ))
        s, d = 1 - quotient(β, 4ν), quotient(α, 4μ)
        return Roots{:III}((halved(s + d), halved(s - d)); scale = (μ, ν), coordinate = c)
    elseif iszero(γ) && !iszero(δ) && !iszero(α)
        ν = signs[1] * halved(squareroot(-δ))
        return Roots{:IIID7}((1 - quotient(β, 4ν),); scale = (-quotient(α, 8), ν), coordinate = c)
    elseif iszero(γ) && iszero(δ) && !iszero(α) && !iszero(β)
        return Roots{:IIID8}(; scale = (quotient(α, 4), -quotient(β, 4)), coordinate = c)
    end
    throw(ArgumentError("$e is solved by quadratures, or becomes the case γ = 0 for 1/u, which solves PIII(-β, -α, -δ, -γ)."))
end
function Roots(e::Equation{4}; signs = (1,))
    α, β = e.parameters
    a1 = signs[1] * squareroot(-2β)
    return Roots{:IV}((a1, halved(2 - a1) - α))
end
function Roots(e::Equation{5}; signs = (1, 1, 1))
    α, β, γ, δ = e.parameters
    iszero(δ) && throw(ArgumentError("P V with δ = 0 is equivalent to P III and has no canonical form here."))
    a1, a3, k = signs .* map(squareroot, (2α, -2β, -2δ))
    return Roots{:V}((a1, halved(1 - a1 - a3 - quotient(γ, k)), a3); scale = (k,), coordinate = e.coordinate)
end
function Roots(e::Equation{6}; signs = (1, 1, 1, 1))
    α, β, γ, δ = e.parameters
    a1, a4, a3, a0 = signs .* map(squareroot, (2α, -2β, 2γ, 1 - 2δ))
    return Roots{:VI}((a1, halved(1 - a0 - a1 - a3 - a4), a3, a4); coordinate = e.coordinate)
end

"The equation with the given roots."
Equation(::Roots{:I}) = PI()
Equation(r::Roots{:II}) = PII(r.a[2] - 1 // 2)
Equation(r::Roots{:III}) = ((_, a, _, b) = r.a; (μ, ν) = r.scale; PIII(4μ * (a - b), 4ν * (1 - a - b), 4μ^2, -4ν^2; r.coordinate))
Equation(r::Roots{:IIID7}) = ((μ, ν) = r.scale; PIII(-8μ, 4ν * r.a[1], zero(μ), -4ν^2; r.coordinate))
Equation(r::Roots{:IIID8}) = ((μ, ν) = r.scale; PIII(4μ, -4ν, zero(μ), zero(μ); r.coordinate))
Equation(r::Roots{:IV}) = PIV(halved(r.a[1] - r.a[3]), -halved(r.a[2]^2))
function Equation(r::Roots{:V})
    (a0, a1, a2, a3), (k,) = r.a, r.scale
    return PV(halved(a1^2), -halved(a3^2), k * (a0 - a2), -halved(k^2); r.coordinate)
end
function Equation(r::Roots{:VI})
    a0, a1, _, a3, a4 = r.a
    return PVI(halved(a1^2), -halved(a4^2), halved(a3^2), halved(1 - a0^2); r.coordinate)
end
PadeTaylor.ODE(r::Roots) = ODE(Equation(r))

"The independent variable of the canonical system: `μν z²` for P III, `k z` for P V, else `z`."
time(::Roots, z) = z
time(r::Union{Roots{:III}, Roots{:IIID7}, Roots{:IIID8}}, z) = r.scale[1] * r.scale[2] * z^2
time(r::Roots{:V}, z) = r.scale[1] * z

# The derivative with respect to ζ, times what makes it polynomial in z: u′ for
# P I, II, IV; z u′ for P III, V; z(z-1) u′ for P VI.
const Euler = Union{Roots{:III}, Roots{:IIID7}, Roots{:IIID8}, Roots{:V}}
clear(::Roots, ::Direct, z, w) = w
clear(::Euler, ::Direct, z, w) = z * w
clear(::Euler, ::Exponential, z, w) = w
clear(::Roots{:VI}, ::Direct, z, w) = z * (z - 1) * w
clear(::Roots{:VI}, ::Exponential, z, w) = (z - 1) * w
clear(::Roots{:VI}, ::Logistic, z, w) = -w
unclear(::Roots, ::Direct, z, w) = w
unclear(::Euler, ::Direct, z, w) = w / z
unclear(::Euler, ::Exponential, z, w) = w
unclear(::Roots{:VI}, ::Direct, z, w) = w / (z * (z - 1))
unclear(::Roots{:VI}, ::Exponential, z, w) = w / (z - 1)
unclear(::Roots{:VI}, ::Logistic, z, w) = -w

"""
    canonical(roots, ζ, (u, v))

The canonical variables `(q, p)` of the state `(u, du/dζ)`.
"""
function canonical(r::Roots, ζ, (u, v))
    z = position(r.coordinate, ζ)
    return raise(r, z, u, clear(r, r.coordinate, z, v))
end
"""
    physical(roots, ζ, (q, p))

The state `(u, du/dζ)` with the canonical variables `(q, p)`: the inverse of
[`canonical`](@ref).
"""
function physical(r::Roots, ζ, (q, p))
    z = position(r.coordinate, ζ)
    u, w = lower(r, z, q, p)
    return u, unclear(r, r.coordinate, z, w)
end

# (u, cleared derivative) ↔ (q, p)
raise(::Roots{:I}, z, u, w) = (u, w)
lower(::Roots{:I}, z, q, p) = (q, p)
raise(::Roots{:II}, z, u, w) = (u, w + u^2 + z / 2)
lower(::Roots{:II}, z, q, p) = (q, p - q^2 - z / 2)

# P III: q = μ z u, and with D = T d/dT = (z/2) d/dz the flow gives p.
function raise(r::Euler, z, u, w)
    μ = r.scale[1]
    q = μ * z * u
    return q, momentum(r, time(r, z), q, μ * z * (u + w) / 2)
end
function lower(r::Euler, z, q, p)
    m = r.scale[1] * z
    u = q / m
    return u, 2 * flow(r, time(r, z), q, p) / m - u
end
flow(r::Roots{:III}, T, q, p) = q * (q * (2p - 1) + r.a[2] + r.a[4]) + T
momentum(r::Roots{:III}, T, q, dq) = ((dq - T) / q - r.a[2] - r.a[4] + q) / (2q)
flow(r::Roots{:IIID7}, T, q, p) = q * (2q * p + r.a[2]) + T
momentum(r::Roots{:IIID7}, T, q, dq) = ((dq - T) / q - r.a[2]) / (2q)
flow(::Roots{:IIID8}, T, q, p) = q * (2q * p + 1)
momentum(::Roots{:IIID8}, T, q, dq) = (dq / q - 1) / (2q)

# P IV: u = -f₁ in f₀′ = f₀(f₁ - f₂) + a₀ and its cyclic images, q = f₁, p = f₂.
raise(r::Roots{:IV}, z, u, w) = (-u, z + (u + (w + r.a[2]) / u) / 2)
lower(r::Roots{:IV}, z, q, p) = (-q, -(q * (2p + q - 2z) + r.a[2]))

# P V: u = 1 - 1/q.
function raise(r::Roots{:V}, z, u, w)
    q = 1 / (1 - u)
    return q, ((q^2 * w + (r.a[2] + r.a[4]) * q - r.a[2]) / (q * (q - 1)) - time(r, z)) / 2
end
flow(r::Roots{:V}, T, q, p) = q * (q - 1) * (2p + T) - (r.a[2] + r.a[4]) * q + r.a[2]
lower(r::Roots{:V}, z, q, p) = (1 - 1 / q, flow(r, time(r, z), q, p) / q^2)

# P VI
drift(r::Roots{:VI}, z, q) = (r.a[1] - 1) * q * (q - 1) + r.a[4] * q * (q - z) + r.a[5] * (q - 1) * (q - z)
raise(r::Roots{:VI}, z, u, w) = (u, (w + drift(r, z, u)) / (2u * (u - 1) * (u - z)))
lower(r::Roots{:VI}, z, q, p) = (q, 2q * (q - 1) * (q - z) * p - drift(r, z, q))

"""
The polynomial Hamiltonian, as a function of the canonical time `T`: `H` for P I,
II, IV, `T H` for P III, V, and `T(T-1) H` for P VI.
"""
hamiltonian(::Roots{:I}, T, q, p) = p^2 / 2 - 2q^3 - T * q
hamiltonian(r::Roots{:II}, T, q, p) = p * (p / 2 - q^2 - T / 2) - r.a[2] * q
hamiltonian(r::Roots{:III}, T, q, p) = q * (q * p * (p - 1) + (r.a[2] + r.a[4]) * p - r.a[2]) + T * p
hamiltonian(r::Roots{:IIID7}, T, q, p) = q * (p * (q * p + r.a[2]) + 1) + T * p
hamiltonian(::Roots{:IIID8}, T, q, p) = q * p * (q * p + 1) - (q + T / q) / 2
hamiltonian(r::Roots{:IV}, T, q, p) = q * p * (q + p - 2T) + r.a[2] * p - r.a[3] * q
hamiltonian(r::Roots{:V}, T, q, p) = q * (q - 1) * p * (p + T) - (r.a[2] + r.a[4]) * q * p + r.a[2] * p + r.a[3] * T * q
hamiltonian(r::Roots{:VI}, T, q, p) = p * (q * (q - 1) * (q - T) * p - drift(r, T, q)) + r.a[3] * (r.a[2] + r.a[3]) * (q - T)

# d(log τ)/dζ over the polynomial Hamiltonian.
weight(::Roots, ::Direct, z) = one(z)
weight(::Union{Roots{:III}, Roots{:IIID7}, Roots{:IIID8}}, ::Direct, z) = 2 / z
weight(::Union{Roots{:III}, Roots{:IIID7}, Roots{:IIID8}}, ::Exponential, z) = 2
weight(::Roots{:V}, ::Direct, z) = 1 / z
weight(::Roots{:V}, ::Exponential, z) = 1
weight(::Roots{:VI}, ::Direct, z) = 1 / (z * (z - 1))
weight(::Roots{:VI}, ::Exponential, z) = 1 / (z - 1)
weight(::Roots{:VI}, ::Logistic, z) = -1

"""
    density(roots, ζ, (u, v))

`d(log τ)/dζ` at the state `(u, du/dζ)`: the Hamiltonian along the solution, in the
coordinate of the equation. Away from the fixed singularities it is holomorphic or
has a simple pole of residue 1, so `τ` is entire where the coordinate opens the
fixed singularities. The jet of the density goes to the core's
`TauKernel(SimplePole(1))`.

```julia
r = Roots(PII(1 // 3))
u = jet(ODE(r), 0 // 1, (1 // 1, 2 // 1), 1 // 1, 10)
density(r, Series([0, 1, 0, 0, 0, 0, 0, 0, 0, 0] .// 1), (u, derivative(u)))
```
"""
function density(r::Roots, ζ, state)
    z = position(r.coordinate, ζ)
    q, p = raise(r, z, state[1], clear(r, r.coordinate, z, state[2]))
    return hamiltonian(r, time(r, z), q, p) * weight(r, r.coordinate, z)
end

# The σ-forms: relations between h, h′ and h″, with h the polynomial Hamiltonian.
sigmaform(::Roots{:I}, T, h, h1, h2) = h2^2 + 4h1^3 + 2 * (T * h1 - h)
sigmaform(r::Roots{:II}, T, h, h1, h2) = 4h2^2 + 16h1^3 + 8h1 * (T * h1 - h) - r.a[2]^2
function sigmaform(r::Roots{:III}, T, h, h1, h2)
    _, a, _, b = r.a
    return (T * h2)^2 - ((a + b) * h1 - a)^2 - 4h1 * (h1 - 1) * (h - T * h1)
end
sigmaform(r::Roots{:IIID7}, T, h, h1, h2) = (T * h2)^2 - (r.a[2] * h1 + 1)^2 - 4h1^2 * (h - T * h1)
sigmaform(::Roots{:IIID8}, T, h, h1, h2) = (T * h2)^2 - 4h1^2 * (h - T * h1) - h1^2 + h1
function sigmaform(r::Roots{:IV}, T, h, h1, h2)
    _, a, b = r.a
    g = -h1 / 2
    return (h2 / 2)^2 - (h - T * h1)^2 + 4g * (g + a) * (g - b)
end
function sigmaform(r::Roots{:V}, T, h, h1, h2)
    _, a1, a2, a3 = r.a
    x = h - T * h1
    return (T * h2)^2 - ((a1 + a3) * h1 + x - a1 * a2)^2 - 4h1 * x * (h1 - a2 - a3)
end
function sigmaform(r::Roots{:VI}, T, h, h1, h2)
    a0, a1, _, a3, a4 = r.a
    b = (a4 + a3, a4 - a3, a0 - 1 + a1, a0 - 1 - a1) .// 2
    e = b[1] * b[3] + b[1] * b[4] + b[3] * b[4]
    s1 = h1 + e
    s = h + e * T - (e + b[2] * (b[1] + b[3] + b[4])) / 2
    return s1 * (T * (T - 1) * h2)^2 + (s1 * (2s - (2T - 1) * s1) + prod(b))^2 - prod(map(c -> s1 + c^2, b))
end

"""
    sigmaresidual(roots, h, ζ)

What is left of the σ-form of the equation, a relation between `h`, `h′` and `h″`,
for the series `h` of the [`density`](@ref) and the series `ζ` of the coordinate. It
vanishes for a density.
"""
function sigmaresidual(r::Roots, h::Series, ζ::Series)
    z = position(r.coordinate, ζ)
    T = time(r, z)
    x = h / weight(r, r.coordinate, z)
    rate = derivative(T)
    d1 = derivative(x) / rate
    return sigmaform(r, T, x, d1, derivative(d1) / rate)
end
