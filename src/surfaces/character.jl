# The Fricke surface of Painlevé VI. The order of the finite poles throughout
# is 0,t,1. A solution column first taken round 0, then t, then 1 is acted on
# by M₁ Mₜ M₀. Reversing this order changes the character coordinates.

using LinearAlgebra: tr
using StaticArrays: SMatrix
using SpecialFunctions: loggamma

export PVICharacter, pvi_residues, pvi_monodromy, pvi_character, fricke, pvi_braid, jimbo

"""
    pvi_residues(t, (q, dq), θ)

Residues `A₀, Aₜ, A₁` of the traceless Fuchsian system
`dY/dλ = (A₀/λ + Aₜ/(λ-t) + A₁/(λ-1)) Y` of a Painlevé VI germ.
Here `dq = dq/dt` and `θ = (θ₀, θₜ, θ₁, θ∞)`, so the usual PVI parameters are
`(α, β, γ, δ) = ((θ∞-1)^2, -θ₀^2, θ₁^2, 1-θₜ^2) ./ 2`.

This gauge has upper right entry `(λ-q)/(λ(λ-t)(λ-1))` and diagonal
residue at infinity `diag(θ∞/2,-θ∞/2)`. It requires `q ∉ {0,t,1}` and
`θ∞ ≠ 0` (when zero, take the equivalent exponent 2). Rational inputs
can be used to compute the matrices exactly.
"""
function pvi_residues(t::Number, state, θ)
    length(state) == 2 || throw(DimensionMismatch("PVI needs a value and derivative."))
    length(θ) == 4 || throw(DimensionMismatch("PVI needs four exponents in order 0,t,1,∞."))
    t, q, dq, θ₀, θₜ, θ₁, θ∞ = promote(t, state..., θ...)
    all(isfinite, (t, q, dq, θ₀, θₜ, θ₁, θ∞)) || throw(ArgumentError("PVI data must be finite."))
    t in (0, 1) && throw(DomainError(t, "The singularities must be distinct."))
    q in (0, t, 1) && throw(DomainError(q, "The PVI residue gauge is singular at 0,t,1."))
    iszero(θ∞) && throw(DomainError(θ∞, "The PVI residue gauge needs θ∞ ≠ 0. Use θ∞ = 2."))

    return _pvi_residues(t, q, dq, θ₀, θₜ, θ₁, θ∞)
end

# Also used over Arb by the enclosed character in lib/Painleve.
function _pvi_residues(t, q, dq, θ₀, θₜ, θ₁, θ∞)
    # Write Aᵢ = [aᵢ bᵢ; cᵢ -aᵢ]. Differentiating b(q) = 0 by the
    # Schlesinger equations gives t(t-1)q' = q(q-1)(1+2(q-t)a(q)).
    b = (-q / t, (t - q) / (t * (t - 1)), (1 - q) / (1 - t))
    s = -θ∞ / 2
    v = (t * (t - 1) * dq - q * (q - 1)) / (2 * (q - t))
    a = (q * s - v, zero(v), (1 - q) * s + v)
    # Adding h bᵢ preserves both ∑aᵢ = s and a(q). Solve ∑cᵢ = 0,
    # a linear equation in h because ∑bᵢ = 0.
    m = (θ₀^2 / 4, θₜ^2 / 4, θ₁^2 / 4)
    h = -sum((m[i] - a[i]^2) / b[i] for i in 1:3) / θ∞
    return ntuple(3) do i
        d = a[i] + h * b[i]
        SMatrix{2, 2}(d, (m[i] - d^2) / b[i], b[i], -d)
    end
end

# Ordered, positively oriented meridians. For t below the real axis take the
# middle stem through (0,1). Above, detour the outer stems around the cluster
# when t is outside the vertical strip. This fixes a continuous marking over
# the twice-slit t-plane, including both banks of each slit.
function _pvi_loops(t)
    T = typeof(real(t))
    x, y = reim(t)
    r = min(abs(t), abs(1 - t), one(T)) / 3
    if y < 0
        b = complex(one(T), one(T)) / 2
        stems = ([b], [b, complex(real(b))], [b])
    elseif 0 < x < 1
        b = t + im * max(one(T) / 2, y)
        stems = ([b], [b], [b])
    else
        iszero(y) && throw(DomainError(t, "The PVI marking has cuts (-∞,0] and [1,∞)."))
        b = t + im * max(one(T) / 2, y)
        outer(u) = [b, complex(u, imag(b)), complex(u)]
        stems = (outer(min(zero(T), x) - 1), [b], outer(max(one(T), x) + 1))
    end
    return map(stems, (zero(t), t, one(t))) do stem, a
        loop = lasso(last(stem), a; radius = r, n = 8)
        [stem[1:end-1]; loop; reverse(stem[1:end-1])]
    end
end

"""
    pvi_monodromy(t, (q, dq), θ; kwargs...)

Three monodromy matrices of the Fuchsian system of [`pvi_residues`](@ref)
on counterclockwise generators at `0,t,1` in the spectral plane. The marking
at `0 < t < 1` uses stems from above, extended to the plane cut from 0 to
−∞ and from 1 to ∞. Keywords such as `tol` and `order` are passed to
[`monodromy_matrix`](@ref). Changing the common base point conjugates the
matrices and leaves their traces invariant.
"""
function pvi_monodromy(t::Number, state, θ; kwargs...)
    A, B, C = pvi_residues(t, state, θ)
    t = complex(float(convert(eltype(A), t)))
    eq = System(2) do z, u
        ntuple(2) do i
            (A[i, 1] * u[1] + A[i, 2] * u[2]) / z +
                (B[i, 1] * u[1] + B[i, 2] * u[2]) / (z - t) +
                (C[i, 1] * u[1] + C[i, 2] * u[2]) / (z - 1)
        end
    end
    return map(_pvi_loops(t)) do path
        monodromy_matrix(eq, path; punctures = (zero(t), t, one(t)), kwargs...)
    end
end

"""
    PVICharacter(theta, pairs)

A point on the SL₂ character variety of the four-punctured sphere, with
local exponents `theta = (θ₀, θₜ, θ₁, θ∞)` and
`pairs = (tr(M₀ Mₜ), tr(Mₜ M₁), tr(M₀ M₁))`. The local traces are
`2cospi.(theta)`. Use [`fricke`](@ref) to check membership numerically.
"""
struct PVICharacter{T <: Number}
    theta::NTuple{4, T}
    pairs::NTuple{3, T}
    function PVICharacter(theta, pairs)
        length(theta) == 4 && length(pairs) == 3 ||
            throw(DimensionMismatch("A PVI character needs four exponents and three pair traces."))
        p = promote(theta..., pairs...)
        all(isfinite, p) || throw(ArgumentError("PVI character data must be finite."))
        return new{typeof(p[1])}(p[1:4], p[5:7])
    end
end

"""
    pvi_character(t, (q, dq), θ; kwargs...)
    pvi_character((M₀, Mₜ, M₁), θ)

Compute the [`PVICharacter`](@ref) of a germ through [`pvi_monodromy`](@ref),
or extract it from the three monodromy matrices in the same conventions.
"""
pvi_character(t::Number, state, θ; kwargs...) = pvi_character(pvi_monodromy(t, state, θ; kwargs...), θ)
function pvi_character(M, θ)
    length(M) == 3 && all(A -> size(A) == (2, 2), M) ||
        throw(DimensionMismatch("Expected three 2 × 2 monodromy matrices."))
    A, B, C = M
    return PVICharacter(θ, (tr(A * B), tr(B * C), tr(A * C)))
end

function _fricke_coefficients(χ)
    a, b, c, d = 2 .* cospi.(χ.theta)
    return (a * b + c * d, b * c + a * d, a * c + b * d,
        a^2 + b^2 + c^2 + d^2 + a * b * c * d - 4)
end

"Residual of the Jimbo–Fricke cubic at a [`PVICharacter`](@ref), zero in exact arithmetic."
function fricke(χ::PVICharacter)
    x, y, z = χ.pairs
    A, B, C, D = _fricke_coefficients(χ)
    return x^2 + y^2 + z^2 + x * y * z - A * x - B * y - C * z + D
end

"""
    pvi_braid(χ, k)
    pvi_braid(χ, word::SheetWord)

Nonlinear monodromy on the character variety. Generator `1` takes the
Painlevé variable `t` counterclockwise around 0 and `2` around 1, from
the open interval (0,1). Negate a generator for its inverse. Each pure
braid is a product of two involutions exchanging the roots of the
Jimbo–Fricke cubic in one coordinate. A word in the standard downward
cuts of `PuncturedPlane([0,1])` acts in path order.
"""
function pvi_braid(χ::PVICharacter, k::Integer)
    return PVICharacter(χ.theta, _braid_pairs(χ, k))
end

# Also used for the enclosed character in Painleve.
function _braid_pairs(χ, k::Integer)
    x, y, z = χ.pairs
    A, B, C, _ = _fricke_coefficients(χ)
    if k == 1
        z = C - z - x * y
        y = B - y - x * z
    elseif k == -1
        y = B - y - x * z
        z = C - z - x * y
    elseif k == 2
        x = A - x - y * z
        z = C - z - x * y
    elseif k == -2
        z = C - z - x * y
        x = A - x - y * z
    else
        throw(ArgumentError("PVI generators are ±1 and ±2."))
    end
    return x, y, z
end
pvi_braid(χ::PVICharacter, w::SheetWord) = foldl(pvi_braid, w.letters; init = χ)

include("jimbo.jl")
