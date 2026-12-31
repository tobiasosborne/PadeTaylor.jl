# Equations with their sources. A case is an equation, given by a function and a
# shape, and a germ in exact numbers at which it is regular.
module Equations

# Glue code runs once, so it is interpreted and not compiled.
Base.Experimental.@compiler_options compile = min optimize = 0 infer = false

using PadeTaylor

export Case, problem, opaque, stretched, painleve, cases, chazy, exact_cases, rows, spread, side_by_side, plain

# Without type parameters, so that the code that handles cases is compiled once.
struct Case
    name::String
    f::Function
    shape::Val      # order of a scalar equation; 0 for a system
    size::Val       # number of components
    centre::Any
    state::Any
end
scalar(name, f, d, centre, state) = Case(name, f, Val(d), Val(1), centre, state)
coupled(name, f, centre, state) = Case(name, f, Val(0), Val(length(state)), centre, state)

build(f, ::Val{D}, ::Val{1}) where {D} = ODE(f; order = D)
build(f, ::Val{0}, ::Val{N}) where {N} = System(f, N)
problem(c::Case) = build(c.f, c.shape, c.size)
opaque(c::Case) = build(Opaque(c.f), c.shape, c.size)

"""
The equation of `v(ζ) = u(ζ / λ) / A`, written out by the chain rule. Its germ is
`(λ z, u / A, u′ / (A λ), …)`, and the Taylor coefficients of its solution in
`t`, with scale `λ R`, are those of `u` with scale `R`, divided by `A`.
"""
stretched(c::Case, λ, A) = stretched(c.f, c.shape, c.size, λ, A)
function stretched(f, ::Val{D}, ::Val{1}, λ, A) where {D}
    g(ζ, v...) = f(ζ / λ, ntuple(j -> v[j] * (A * λ^(j - 1)), Val(D))...) / (A * λ^D)
    return ODE(g; order = D)
end
function stretched(f, ::Val{0}, ::Val{N}, λ, A) where {N}
    return System((ζ, v) -> map(w -> w / (A * λ), f(ζ / λ, map(x -> x * A, v))), N)
end

# --- The Painlevé equations -----------------------------------------------
#
# I and II: Fornberg & Weideman, Found. Comput. Math. 14 (2014), eqs (1), (2).
# III, V and VI: Fasondini, Fornberg & Weideman, J. Comput. Phys. 344 (2017), §2.
# IV: Reeger & Fornberg, Physica D 280 (2014), eq. (1).
const α, β, γ, δ = 1 // 2, -2 // 3, 3 // 4, -5 // 7
const painleve = (
    (z, u, p) -> 6u^2 + z,
    (z, u, p) -> 2u^3 + z * u + α,
    (z, u, p) -> p^2 / u - p / z + (α * u^2 + β) / z + γ * u^3 + δ / u,
    (z, u, p) -> p^2 / (2u) + 3 // 2 * u^3 + 4z * u^2 + 2 * (z^2 - α) * u + β / u,
    (z, u, p) -> (1 / (2u) + 1 / (u - 1)) * p^2 - p / z + (u - 1)^2 / z^2 * (α * u + β / u) + γ * u / z + δ * u * (u + 1) / (u - 1),
    (z, u, p) -> 1 // 2 * (1 / u + 1 / (u - 1) + 1 / (u - z)) * p^2 - (1 / z + 1 / (z - 1) + 1 / (u - z)) * p +
        u * (u - 1) * (u - z) / (z^2 * (z - 1)^2) *
        (α + β * z / u^2 + γ * (z - 1) / (u - 1)^2 + δ * z * (z - 1) / (u - z)^2),
)

# Chazy's equation has the rational solutions -6/(z - c): u‴ = 36/(z-c)⁴,
# 2uu″ = 144/(z-c)⁴ and 3u′² = 108/(z-c)⁴.
const chazy = scalar("Chazy", (z, u, p, q) -> 2u * q - 3p^2, 3, big(0) // 1, (big(3) // 1, 3 // 2, 3 // 2)) # -6/(z - 2)

"""
The equation as it is, in the form of [`stretched`](@ref). All stretched forms of
an equation have the same type and are compiled together.
"""
plain(c::Case) = stretched(c, big(1) // 1, big(1) // 1)

"Cases whose germ is a rational point, so that every coefficient is rational."
const exact_cases = [
    (scalar("Painlevé $n", painleve[i], 2, big(2) // 3, (big(3) // 2, -big(1) // 5)) for (i, n) in enumerate(("I", "II", "III", "IV", "V", "VI")))...,
    scalar("tangent", (z, u) -> 1 + u^2, 1, big(0) // 1, big(1) // 2),
    scalar("Weierstrass", (z, u, p) -> 6u^2, 2, big(0) // 1, (big(5) // 4, big(2) // 3)),
    scalar("Airy", (z, u, p) -> z * u, 2, big(1) // 3, (big(2) // 7, big(-3) // 5)),
    chazy,
    scalar("fourth order", (z, u, p, q, r) -> u * r - p * q + z / (1 + u^2), 4, big(1) // 2, (big(1) // 3, big(2) // 1, big(-1) // 4, big(1) // 1)),
    coupled("Euler top", (z, u) -> (u[2] * u[3], -u[1] * u[3], -(1 // 3) * u[1] * u[2]), big(0) // 1, (big(1) // 4, big(1) // 1, big(3) // 4)),
    coupled("four components", (z, u) -> (u[2] / u[4], u[3] - z * u[1], u[4]^2, -u[1] * u[2] + 1), big(1) // 5, (big(1) // 1, big(-1) // 2, big(1) // 3, big(2) // 1)),
]
"Every function the tracer knows, at a germ where all of them are defined."
const cases = [
    exact_cases...,
    scalar(
        "all functions", (z, u, p) -> exp(-u) * sin(z * u) + tanh(p) / sqrt(1 + u^2) + log(u) * cos(p) - atan(u * z) +
            asin(u / 5) * sinh(z) - cosh(p) * tan(z) + (1 + z)^(1 // 3) * u^0.7 + inv(u + p^3) + u^z,
        2, big(2) // 5, (big(3) // 2, big(1) // 4)
    ),
]

"The components of a jet."
rows(u::Series) = (u,)
rows(u) = Tuple(u)
"The largest error of any coefficient, in units of `(k+1) eps max|U|`."
function spread(u, reference)
    top = maximum(s -> maximum(abs, s), rows(reference))
    T = eltype(first(rows(u)))
    return Float64(maximum(maximum(abs(a[k] - b[k]) / (k + 1) for k in 0:order(a)) for (a, b) in zip(rows(u), rows(reference))) / (top * eps(real(T))))
end

"""
`f(c)` for every case, on all threads. Nearly all the time of these tests is
compilation. Only results are computed this way: the assertions stay in one
task, where every version of `Test` records them.
"""
function side_by_side(f, cases)
    tasks = [Threads.@spawn f(c) for c in cases]
    for t in tasks # all of them, also when one fails: it is reported below
        try
            wait(t)
        catch
        end
    end
    return map(fetch, tasks)
end

end
