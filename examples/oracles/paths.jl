# An integrator for Painlevé III and V of its own: nothing here comes from the engine or from `Painleve`. It solves the
# equations in ζ = log z by Taylor series of high order with recurrences written out by hand, along paths that keep away
# from the poles, and counts the poles in a box by a contour integral of a Hamiltonian.
#
# Painlevé III: u″ = (u′² + δz²)/u + z(αu² + β) + γz²u³
# Painlevé V:   u″ = (1/(2u) + 1/(u-1))u′² + (u-1)²(αu + β/u) + γzu + δz²u(u+1)/(u-1),  ′ = d/dζ, z = exp(ζ)
module PathOracle

const Number = Complex{BigFloat}
struct Equation{N}
    parameters::NTuple{4,Number}
end

# Vectors of complex numbers in Arb's memory, and its dot product: the convolutions of the recurrences without garbage
import Nemo
const lib = Nemo.libflint
const SIZE = 96 # bytes of an acb_struct, the imaginary part half way
mutable struct Coefficients <: AbstractVector{Complex{BigFloat}}
    const p::Ptr{Cvoid}
    const n::Int
    function Coefficients(n)
        v = new(ccall((:_acb_vec_init, lib), Ptr{Cvoid}, (Int,), n), n)
        return finalizer(v -> ccall((:_acb_vec_clear, lib), Cvoid, (Ptr{Cvoid}, Int), v.p, v.n), v)
    end
end
Base.size(v::Coefficients) = (v.n,)
part(p) = (x = BigFloat(); ccall((:arf_get_mpfr, lib), Cint, (Ref{BigFloat}, Ptr{Cvoid}, Cint), x, p, 0); x)
Base.getindex(v::Coefficients, k::Int) = (@boundscheck checkbounds(v, k); p = v.p + SIZE * (k - 1); GC.@preserve v complex(part(p), part(p + SIZE ÷ 2)))
function Base.setindex!(v::Coefficients, z, k::Int)
    @boundscheck checkbounds(v, k)
    p = v.p + SIZE * (k - 1)
    z = Complex{BigFloat}(z)
    GC.@preserve v begin
        ccall((:arf_set_mpfr, lib), Cvoid, (Ptr{Cvoid}, Ref{BigFloat}), p, z.re)
        ccall((:arf_set_mpfr, lib), Cvoid, (Ptr{Cvoid}, Ref{BigFloat}), p + SIZE ÷ 2, z.im)
    end
    return z
end
zero_vector(N) = Coefficients(N + 1) # starts at zero

# Sum of a[i]b[n-i] over from ≤ i ≤ n, where the vectors start at index 1 for the order 0
function conv(a, b, n, from=0)
    r = Coefficients(1)
    GC.@preserve a b r ccall((:acb_approx_dot, lib), Cvoid, (Ptr{Cvoid}, Ptr{Cvoid}, Cint, Ptr{Cvoid}, Int, Ptr{Cvoid}, Int, Int, Int),
        r.p, C_NULL, 0, a.p + SIZE * from, 1, b.p + SIZE * (n - from), -1, n + 1 - from, precision(BigFloat))
    return r[1]
end

function exponential(ζ, N)
    Z = zero_vector(N)
    Z[1] = exp(ζ)
    for n in 1:N
        Z[n+1] = Z[n] / n
    end
    ZZ = zero_vector(N)
    foreach(n -> ZZ[n+1] = conv(Z, Z, n), 0:N)
    return Z, ZZ
end

"The Taylor coefficients of `u` about `ζ`, up to the order N."
function series(e::Equation{3}, ζ, u, v, N)
    α, β, γ, δ = e.parameters
    Z, ZZ = exponential(ζ, N)
    U, V, S, ZU, W = ntuple(_ -> zero_vector(N), 5)
    U[1], V[1] = u, v
    # u u″ = v² + δz² + αzu³ + βzu + γz²u⁴, with s = zu²: zu³ = us and z²u⁴ = s²
    for n in 0:(N-1)
        zu = ZU[n+1] = conv(Z, U, n)
        S[n+1] = conv(ZU, U, n)
        t = conv(V, V, n) + δ * ZZ[n+1] + α * conv(S, U, n) + β * zu + γ * conv(S, S, n)
        n > 0 && (t -= conv(U, W, n, 1))
        w = W[n+1] = t / u
        V[n+2] = w / (n + 1)
        U[n+2] = V[n+1] / (n + 1)
    end
    return U
end
function series(e::Equation{5}, ζ, u, v, N)
    α, β, γ, δ = e.parameters
    Z, ZZ = exponential(ζ, N)
    U, V, W, Y, D, VV, YY, Y3, UU, Q, P = ntuple(_ -> zero_vector(N), 11)
    U[1], V[1] = u, v
    d = 2u * (u - 1)
    # With y = u - 1 and d = 2uy:  d u″ = (3u - 1)v² + 2y³(αu² + β) + 2γz u²y + 2δz²u²(u+1)
    for n in 0:(N-1)
        Y[n+1] = n == 0 ? u - 1 : U[n+1]
        uu = UU[n+1] = conv(U, U, n)
        D[n+1] = 2 * conv(U, Y, n)
        vv = VV[n+1] = conv(V, V, n)
        YY[n+1] = conv(Y, Y, n)
        y3 = Y3[n+1] = conv(YY, Y, n)
        q = Q[n+1] = conv(UU, Y, n)
        P[n+1] = q + 2uu
        t = 3 * conv(U, VV, n) - vv + 2 * (α * conv(Y3, UU, n) + β * y3 + γ * conv(Z, Q, n) + δ * conv(ZZ, P, n))
        n > 0 && (t -= conv(D, W, n, 1))
        w = W[n+1] = t / d
        V[n+2] = w / (n + 1)
        U[n+2] = V[n+1] / (n + 1)
    end
    return U
end

"The distance to the next singularity, from the last coefficients."
function radius(U)
    N = length(U) - 1
    m = maximum(k -> Float64(abs(U[k+1] / U[1]))^(1 / k), (N - 7):N)
    return 1 / m
end
"The sum of the series and of its derivative."
function horner(U, h)
    r = Coefficients(3)
    r[3] = h
    GC.@preserve U r ccall((:_acb_poly_evaluate2, lib), Cvoid, (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Int, Ptr{Cvoid}, Int),
        r.p, r.p + SIZE, U.p, length(U), r.p + 2SIZE, precision(BigFloat))
    return r[1], r[2]
end

# The equation is singular at the zeros of u (and at u = 1 for Painlevé V), and a step from there loses digits. The
# solution is analytic at those points, so the steps need not avoid them, only the centres have to.
hazard(::Equation{3}, u) = max(abs(u), 1 / abs(u))
hazard(::Equation{5}, u) = max(abs(u), 1 / abs(u), 1 / abs(u - 1))

"A point of the tree: the Taylor series there, valid up to `reach`."
struct Node
    ζ::Number
    U::Coefficients
    reach::Float64
end
const STEP = 0.45
order() = ceil(Int, 1.05 * precision(BigFloat) * log(2) / -log(STEP))
function node(e, ζ, u, v)
    U = series(e, ζ, u, v, order())
    return Node(ζ, U, STEP * radius(U))
end
"`(u, u′)` at ζ, which has to lie within reach."
state(n::Node, ζ) = (abs(ζ - n.ζ) <= n.reach || error("$ζ is out of reach."); horner(n.U, ζ - n.ζ))

"""
The node next to `target` at the end of a path from `n`. Each step goes to the point of a fan towards the target where
u is least close to ∞, 0 (and 1), as in the pole vaulting of Fornberg and Weideman.
"""
function walk(e, n::Node, target; path=nothing)
    for _ in 1:10^5
        d = ComplexF64(target - n.ζ)
        abs(d) <= n.reach && return n
        h = min(0.95 * n.reach, abs(d))
        best = nothing
        for θ in (0, 1, -1, 2, -2) .* (π / 8) # at most π/4, so that every step comes closer
            s = h * d / abs(d) * cis(θ)
            u, v = horner(n.U, Number(s))
            g = Float64(hazard(e, u)) * (1 + 0.1abs(θ))
            (isnothing(best) || g < best[1]) && (best = (g, s, u, v))
        end
        _, s, u, v = best
        n = node(e, n.ζ + Number(s), u, v)
        isnothing(path) || push!(path, n)
    end
    error("No path leads to $target.")
end

# Functions with the residue 1 at every pole of u, and no other singularity but those that the winding number takes away.
# III: K = (u′/u)²/2 - z(αu - β/u) - z²(γu² - δ/u²)/2 has the residue 1 at poles and zeros of u, and u′/u has -1 and 1.
density(e::Equation{3}, z, u, v) = ((α, β, γ, δ) = e.parameters; L = v / u;
    (L^2 / 2 - z * (α * u - β / u) - z^2 * (γ * u^2 - δ / u^2) / 2 - L) / 2)
# V: K = u′²/(2u(u-1)²) - αu + β/u + γz/(u-1) + δz²u/(u-1)² has the residue 1 where u = 1, and u′/(u-1) has -1 and 1.
density(e::Equation{5}, z, u, v) = ((α, β, γ, δ) = e.parameters; y = u - 1;
    v^2 / (2u * y^2) - α * u + β / u + γ * z / y + δ * z^2 * u / y^2 - v / y)

"The pole of u next to `p`, from the series of 1/u about a point of the path that is near, by Newton's method."
function pole(e, n::Node, p, distance)
    p = Number(p)
    m = walk(e, n, p + distance * cis(Float64(angle(n.ζ - p))))
    u, v = state(m, p + distance * cis(Float64(angle(n.ζ - p))))
    m = node(e, p + distance * cis(Float64(angle(n.ζ - p))), u, v)
    N = lastindex(m.U) - 1
    R = zero_vector(N)
    r = R[1] = 1 / m.U[1]
    for k in 1:N
        R[k+1] = -r * conv(m.U, R, k, 1)
    end
    x = p - m.ζ
    for _ in 1:20
        f, d = horner(R, x)
        x -= f / d
    end
    return m.ζ + x
end

"The integral of the density over 2πi along the segment from `a` to `b`, and the last node."
function integral(e, n::Node, a, b; points)
    x, w = points
    s = zero(Number)
    at = a
    while at != b
        n = abs(at - n.ζ) < n.reach / 2 ? n : ((u, v) = state(n, at); node(e, at, u, v))
        d = b - at
        h = abs(d) <= n.reach / 2 ? d : Number(d * (n.reach / 2 / abs(d)))
        for i in eachindex(x)
            ζ = at + h * x[i]
            u, v = horner(n.U, ζ - n.ζ)
            s += h * w[i] * density(e, exp(ζ), u, v)
        end
        at = abs(d) <= n.reach / 2 ? b : at + h
    end
    return s / (2 * big(π) * im), n
end
end
