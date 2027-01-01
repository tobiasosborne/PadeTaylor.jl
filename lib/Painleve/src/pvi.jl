# Named solutions of Painlevé VI with their sheets: Picard's, Hitchin's and algebraic ones.

"""
    PVIBranches

A solution of Painlevé VI with finitely many branches, from [`pvi_branches`](@ref). `S(z; branch=1)` is its value on a branch. `S.loops` holds two
permutations: a turn about `0` takes the branch `i` to `S.loops[1][i]`, and one about `1` to `S.loops[2][i]`, both anticlockwise from the
domain of [`PVISurface`](@ref). `S.surface` has the atlas of each branch in `τ`, and [`branching`](@ref) the cycles and the genus.
"""
struct PVIBranches{S}
    surface::S
    branches::Vector{SheetWord}
    loops::NTuple{2, Vector{Int}}
end
Base.length(S::PVIBranches) = length(S.branches)
Base.show(io::IO, S::PVIBranches) = print(io, "PVIBranches(", length(S), " branches of genus ", branching(S).genus, ", ",
    sum(length, values(S.surface.sheets)), " charts)")
for f in (:(PadeTaylor.homogeneous), :(PadeTaylor.chordal_error_at))
    @eval $f(S::PVIBranches, z::Number; branch = 1) = $f(S.surface, z; sheet = S.branches[branch])
end
(S::PVIBranches)(z::Number; branch = 1) = S.surface(z; sheet = S.branches[branch])

"""
    branching(S) -> (; zero, one, infinity, genus)

The lengths of the cycles of the branches of a [`PVIBranches`](@ref) or [`PVIOrbit`](@ref) about `z = 0`, `1` and `∞`, and the genus of the surface on which the solution is single-valued, by
Riemann–Hurwitz.
"""
function branching(S)
    a, b = S.loops
    cycles = map((a, b, b[a])) do p
        seen, lengths = falses(length(p)), Int[]
        for i in eachindex(p)
            n = 0
            while !seen[i]
                seen[i], i, n = true, p[i], n + 1
            end
            n > 0 && push!(lengths, n)
        end
        sort!(lengths; rev = true)
    end
    n = length(a)
    return (; zero = cycles[1], one = cycles[2], infinity = cycles[3], genus = (2 - 2n + sum(c -> n - length(c), cycles)) ÷ 2)
end

"""
    pvi_branches(e, z, (u, u′); maxbranches=100, height=2, T=Float64, tol, germ_tol, kernel)

The solution of `e = PVI(α, β, γ, δ)` with the value `u` and the derivative `u′ = du/dz` at `z`, if it has finitely many branches: an algebraic solution. The
atlas goes over from sheet to sheet by turns about `0` and `1`. A sheet on which the solution and its derivative agree
with those on an earlier one is that one, so the surface closes. Throws an error if there are more than `maxbranches`.
Returns a [`PVIBranches`](@ref).
"""
function pvi_branches(e::Equation{6}, z::Number, state; maxbranches::Integer = 100, height = 2, T::Type = Float64,
                      tol = T === Float64 ? 1e-12 : T(10)^-50, germ_tol = T === Float64 ? 1e-23 : T(tol) / T(10)^10,
                      kernel = T === Float64 ? PadeKernel(20, 20) : PadeKernel(44, 44))
    q, seed, grow, Y = _sheet_grower(e, z, state, height, T, tol, germ_tol, kernel)
    words, loops = [SheetWord()], (Int[], Int[])
    atlases = [grow(seed, SheetWord(), Threads.nthreads())]
    # Errors are far below this and the distance of two branches at a point of the side is far above, unless they cross there with the same slope.
    same(a, b) = abs(a - b) <= sqrt(T(tol)) * (1 + abs(a) + abs(b))
    i = 1
    while i <= length(atlases)
        for k in 1:2
            g = _cross(atlases[i], k, Y)
            u = PadeTaylor._narrow.(Tuple(g.state))
            j = findfirst(A -> g.z in A && all(same.(derivatives(A, g.z, Val(2)), u)), atlases)
            if isnothing(j)
                length(atlases) < maxbranches || error("More than $maxbranches branches. Use `pvi_surface` for a solution with infinitely many.")
                push!(words, SheetWord([words[i].letters; k]))
                push!(atlases, grow(g, last(words), Threads.nthreads()))
                j = length(atlases)
            end
            push!(loops[k], j)
        end
        i += 1
    end
    return PVIBranches(PVISurface(q, Dict(zip(words, atlases)), Y), words, loops)
end

# The logarithmic derivatives of θ₁ for the periods 1 and τ: ζ(w) - η₁w, and -℘ and -℘′ up to the constant of ℘
function _theta_logs(w, τ)
    c = big(π) * im
    N = ceil(Int, sqrt(precision(BigFloat) * log(2) / (π * Float64(imag(τ)))) + abs(Float64(imag(w))) / Float64(imag(τ))) + 3
    t = zeros(Complex{BigFloat}, 4)
    for n in (-N):N
        k = 2c * (n + big(1) / 2)
        e = (isodd(n) ? -1 : 1) * exp(c * (n + big(1) / 2)^2 * τ + k * w)
        t .+= (e, k * e, k^2 * e, k^3 * e)
    end
    a, b, d = t[2] / t[1], t[3] / t[1], t[4] / t[1]
    return a, b - a^2, d - 3a * b + 2a^3
end
# u at τ of Picard's solution, or of Hitchin's
function _elliptic_value(a, b, τ, hitchin)
    ℘(w) = -_theta_logs(w, τ)[2]
    e₁, e₂ = ℘(big(1) / 2), ℘(τ / 2)
    ζ, minus℘, minus℘′ = _theta_logs(a + b * τ, τ)
    X = -minus℘
    hitchin && (X -= minus℘′ / (2 * (ζ + 2big(π) * im * b)))
    return (X - e₂) / (e₁ - e₂)
end
# A point z and the state there, moderate and clear of the values where the equation is singular
function _elliptic_state(a, b, hitchin)
    n = max(precision(BigFloat), 160)
    return setprecision(BigFloat, 4n) do
        a, b = big(a), big(b)
        u(τ) = _elliptic_value(a, b, τ, hitchin)
        function bad(τ)
            z = ComplexF64(position(Modular(), τ))
            v = ComplexF64(u(τ))
            x = abs(v) + inv(abs(v)) + inv(abs(v - 1)) + inv(abs(v - z))
            return isfinite(x) ? x : Inf
        end
        τ = Complex{BigFloat}(argmin(bad, [complex(x, y) for x in big.(-3:3) ./ 10 for y in big.(8:13) ./ 10]))
        h = big(2.0)^(-n)
        slope = (8 * (u(τ + h) - u(τ - h)) - (u(τ + 2h) - u(τ - 2h))) / 12h
        z = position(Modular(), τ)
        return z, (u(τ), slope / speed_at(Modular(), τ))
    end
end
function _pvi_elliptic(e, a, b, hitchin; kwargs...)
    all(x -> isinteger(2x), (a, b)) && throw(ArgumentError("a and b must not both be integers or half-integers."))
    z, state = _elliptic_state(a, b, hitchin)
    return a isa Union{Integer, Rational} && b isa Union{Integer, Rational} ? pvi_branches(e, z, state; kwargs...) : pvi_surface(e, z, state; kwargs...)
end

"""
    pvi_picard(a, b; turns=3, height=2, T=Float64, tol, kernel)

Picard's solution of Painlevé VI with the parameters `(0, 0, 0, 1/2)`, on its sheets:

    u = (℘(a + bτ) - e₂) / (e₁ - e₂),     z = λ(τ) = (e₃ - e₂) / (e₁ - e₂),

where `℘` has the periods `1` and `τ`, and `e₁`, `e₂`, `e₃` are its values at `1/2`, `τ/2` and `(1 + τ)/2`. All solutions with these parameters are of
this form, except for some degenerate ones. In general it has infinitely many sheets, and the result is a [`PVISurface`](@ref) with those of at most `turns`
loops. If `a` and `b` are integers or of type `Rational` the solution is algebraic, and the result is a [`PVIBranches`](@ref) with all of its branches.

    S = pvi_picard(0.37 + 0.21im, 0.23 - 0.34im; turns = 2)
    S(0.5 + 0.2im; sheet = SheetWord([1, 2]))     # after a turn about 0 and one about 1
    pvi_picard(1 // 5, 2 // 5)                    # 12 branches
"""
pvi_picard(a::Number, b::Number; kwargs...) = _pvi_elliptic(PVI(0, 0, 0, 1 // 2), a, b, false; kwargs...)
"""
    pvi_hitchin(a, b; turns=3, height=2, T=Float64, tol, kernel)

Hitchin's solution of Painlevé VI with the parameters `(1/8, -1/8, 1/8, 3/8)`, on its sheets. In the notation of [`pvi_picard`](@ref) it is

    u = (X - e₂) / (e₁ - e₂),     X = ℘(w) + ℘′(w) / (2 (ζ(w) - a η₁ - b η₂)),     w = a + bτ,

where `ζ` grows by `η₁` and `η₂` over the periods `1` and `τ`. For rational `a` and `b` it is algebraic, and comes from Poncelet polygons.
Returns a [`PVISurface`](@ref) or a [`PVIBranches`](@ref), like `pvi_picard`.
"""
pvi_hitchin(a::Number, b::Number; kwargs...) = _pvi_elliptic(PVI(1 // 8, -1 // 8, 1 // 8, 3 // 8), a, b, true; kwargs...)

"""
    pvi_parametrisation(name) -> (; parameters, u, z)

An algebraic solution of Painlevé VI as two rational functions of a parameter `s` over the rationals, and the parameters `(α, β, γ, δ)`:

- `:root`: `u = √z`, 2 branches,
- `:tetrahedral`: 3 branches,
- `:octahedral`: 4 branches,
- `:dubrovin_mazzocco`: the solution of Dubrovin and Mazzocco for the tetrahedron `A₃`, 4 branches,
- `:klein`: Boalch's solution from Klein's reflection group of order 336, 7 branches.

`pvi_residual(p)` is the residual of the equation as a rational function of `s`, which is zero.
"""
function pvi_parametrisation(name::Symbol)
    _, s = Nemo.polynomial_ring(Nemo.QQ, "s"; cached = false)
    name === :root && return (; parameters = (1 // 3, -1 // 3, 1 // 5, 3 // 10), u = s // one(s), z = s^2 // one(s))
    name === :tetrahedral && return (; parameters = (1 // 18, -1 // 18, 25 // 72, 11 // 72), u = -(s - 1) * (s + 2) // (s * (s + 1)),
        z = (s - 1)^2 * (s + 2) // ((s + 1)^2 * (s - 2)))
    name === :octahedral && return (; parameters = (1 // 72, -1 // 72, 1 // 8, 11 // 72), u = -(s - 1) // s, z = (s - 1)^3 * (s + 1) // (s^3 * (s - 2)))
    name === :dubrovin_mazzocco && return (; parameters = (9 // 8, 0 // 1, 0 // 1, 1 // 2),
        u = (s - 1)^2 * (1 + 3s) * (9s^2 - 5)^2 // ((1 + s) * (25 - 207s^2 + 1539s^4 + 243s^6)), z = (s - 1)^3 * (1 + 3s) // ((s + 1)^3 * (3s - 1)))
    name === :klein && return (; parameters = (9 // 98, -2 // 49, 2 // 49, 45 // 98),
        u = -(5s^2 - 8s + 5) * (7s^2 - 7s + 4) // (s * (s - 2) * (s + 1) * (2s - 1) * (4s^2 - 7s + 7)),
        z = (7s^2 - 7s + 4)^2 // (s^3 * (4s^2 - 7s + 7)^2))
    throw(ArgumentError("The names are :root, :tetrahedral, :octahedral, :dubrovin_mazzocco and :klein."))
end
function _derivative(f)
    p, q = numerator(f), denominator(f)
    return (Nemo.derivative(p) * q - p * Nemo.derivative(q)) // q^2
end
"The residual of Painlevé VI for a [`pvi_parametrisation`](@ref)."
function pvi_residual(p)
    u, z = p.u, p.z
    α, β, γ, δ = map(x -> Nemo.QQ(x), p.parameters)
    d = _derivative(z)
    v = _derivative(u) // d
    w = _derivative(v) // d
    return w - (1 // u + 1 // (u - 1) + 1 // (u - z)) * v^2 // 2 + (1 // z + 1 // (z - 1) + 1 // (u - z)) * v -
           u * (u - 1) * (u - z) // (z^2 * (z - 1)^2) * (α + β * z // u^2 + γ * (z - 1) // (u - 1)^2 + δ * z * (z - 1) // (u - z)^2)
end

"""
    pvi_algebraic(name; height=2, T=Float64, tol, kernel)

An algebraic solution of Painlevé VI with all of its branches, as a [`PVIBranches`](@ref). The names and the exact solutions are those of
[`pvi_parametrisation`](@ref). Only the value and the derivative at one point come from there. The branches, and how they are connected, come from continuation.

    S = pvi_algebraic(:klein)
    branching(S)
    S(0.5 + 0.2im; branch = 3)
"""
function pvi_algebraic(name::Symbol; kwargs...)
    p = pvi_parametrisation(name)
    v = _derivative(p.u) // _derivative(p.z)
    at(f, s) = (x = Nemo.QQ(s); d = Nemo.evaluate(denominator(f), x); iszero(d) ? nothing : Rational{BigInt}(Nemo.evaluate(numerator(f), x) // d))
    function bad(s)
        z, u, w = at(p.z, s), at(p.u, s), at(v, s)
        any(isnothing, (z, u, w)) && return Inf
        x = sum(y -> iszero(y) ? Inf : abs(Float64(y)) + inv(abs(Float64(y))), (z, z - 1, u, u - 1, u - z)) + abs(Float64(w))
        return x
    end
    s = argmin(bad, [k // 23 for k in -69:69])
    return pvi_branches(PVI(p.parameters...), big(at(p.z, s)), (big(at(p.u, s)), big(at(v, s))); kwargs...)
end
