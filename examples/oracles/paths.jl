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
"`k` vectors of this task to be used again. Their entries have to be written before they are read."
function workspace(k, N)
    vs = get!(() -> Coefficients[], task_local_storage(), (:paths, N))::Vector{Coefficients}
    while length(vs) < k
        push!(vs, zero_vector(N))
    end
    return vs
end
# One number of Arb on the stack. All zero bytes are the number zero.
const Scratch = NTuple{SIZE ÷ 8,UInt64}
scratch() = Ref{Scratch}(ntuple(_ -> UInt64(0), SIZE ÷ 8))
function take!(r::Ref{Scratch})
    GC.@preserve r begin
        p = Ptr{Cvoid}(pointer_from_objref(r))
        x = complex(part(p), part(p + SIZE ÷ 2))
        ccall((:acb_clear, lib), Cvoid, (Ptr{Cvoid},), p)
    end
    return x
end

# Sum of a[i]b[n-i] over from ≤ i ≤ n, where the vectors start at index 1 for the order 0
function conv(a, b, n, from=0)
    r = scratch()
    GC.@preserve a b ccall((:acb_approx_dot, lib), Cvoid, (Ref{Scratch}, Ptr{Cvoid}, Cint, Ptr{Cvoid}, Int, Ptr{Cvoid}, Int, Int, Int),
        r, C_NULL, 0, a.p + SIZE * from, 1, b.p + SIZE * (n - from), -1, n + 1 - from, precision(BigFloat))
    return take!(r)
end

function exponential(Z, ZZ, ζ, N)
    Z[1] = exp(ζ)
    for n in 1:N
        Z[n+1] = Z[n] / n
    end
    foreach(n -> ZZ[n+1] = conv(Z, Z, n), 0:N)
    return Z, ZZ
end

"The Taylor coefficients of `u` about `ζ`, up to the order N."
function series(e::Equation{3}, ζ, u, v, N)
    α, β, γ, δ = e.parameters
    Z, ZZ, V, S, ZU, W = workspace(6, N)
    exponential(Z, ZZ, ζ, N)
    U = zero_vector(N)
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
    Z, ZZ, V, W, Y, D, VV, YY, Y3, UU, Q, P = workspace(12, N)
    exponential(Z, ZZ, ζ, N)
    U = zero_vector(N)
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
    # Next to a pole the coefficients are too large for Float64.
    return minimum(k -> exp(Float64(log(abs(U[1] / U[k+1]))) / k), (N - 7):N)
end
"The sum of the series and of its derivative."
function horner(U, h)
    h = Number(h)
    x, y, z = scratch(), scratch(), scratch()
    GC.@preserve U z begin
        p = Ptr{Cvoid}(pointer_from_objref(z))
        ccall((:arf_set_mpfr, lib), Cvoid, (Ptr{Cvoid}, Ref{BigFloat}), p, h.re)
        ccall((:arf_set_mpfr, lib), Cvoid, (Ptr{Cvoid}, Ref{BigFloat}), p + SIZE ÷ 2, h.im)
        ccall((:_acb_poly_evaluate2, lib), Cvoid, (Ref{Scratch}, Ref{Scratch}, Ptr{Cvoid}, Int, Ref{Scratch}, Int),
            x, y, U.p, length(U), z, precision(BigFloat))
        ccall((:acb_clear, lib), Cvoid, (Ptr{Cvoid},), p)
    end
    return take!(x), take!(y)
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
    # The series of 1/u ends at the nearest zero of u, which may be close to the pole. So start from closer until the
    # result lies inside its disc.
    x = p
    for d in distance ./ (1, 4, 16, 64)
        s = p + d * cis(Float64(angle(n.ζ - p)))
        u, v = state(walk(e, n, s), s)
        x, converges = zero_of_inverse(node(e, s, u, v), p)
        converges && break
    end
    return x
end
function zero_of_inverse(m, p)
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
    return m.ζ + x, abs(x) < 0.8radius(R)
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

# Painlevé VI in the variable z itself. Paths are followed in τ, z = λ(τ), which keeps their homotopy class: a step goes
# from z(τ) to z(τ′) inside a disc where the Taylor series about z(τ) converges. That disc contains neither 0 nor 1.

"`λ(τ)` and its derivative, from Arb's theta functions."
function lambda(τ)
    R = Nemo.ArbField(precision(BigFloat) + 20)
    C = Nemo.AcbField(precision(BigFloat) + 20)
    _, t2, t3, t4 = Nemo.jacobi_theta(C(0), C(R(BigFloat(real(τ))), R(BigFloat(imag(τ)))))
    z = (t2 / t3)^4
    mid(x) = complex(BigFloat(Nemo.midpoint(real(x))), BigFloat(Nemo.midpoint(imag(x))))
    w = mid(z)
    return w, im * (big(π) * w) * mid(t4^4)
end

function series(e::Equation{6}, z, u, v, N)
    α, β, γ, δ = e.parameters
    # With a = u, b = u - 1, c = u - z, q = z(z-1), d = 2abc:
    # q²d u″ = q²(ab + bc + ca)v² - 2q((2z-1)abc + q ab)v + 2(α(abc)² + βz(bc)² + γ(z-1)(ca)² + δq(ab)²)
    q, Z, Z1, H, QQ, V, W, B, C, AB, BC, CA, ABC, VV, G, L, AB2, BC2, CA2, K, QAB, HABC = workspace(22, N)
    U = zero_vector(N)
    poly!(p, cs...) = foreach(k -> p[k] = k <= length(cs) ? cs[k] : zero(z), 1:(N+1))
    q0 = z * (z - 1)
    poly!(q, q0, 2z - 1, one(z))
    poly!(Z, z, one(z))
    poly!(Z1, z - 1, one(z))
    poly!(H, 2z - 1, 2one(z))
    foreach(n -> QQ[n+1] = conv(q, q, n), 0:N)
    U[1], V[1] = u, v
    lead = 2 * q0^2 * u * (u - 1) * (u - z)
    for n in 0:(N-1)
        un = U[n+1]
        B[n+1] = n == 0 ? un - 1 : un
        C[n+1] = n == 0 ? un - z : n == 1 ? un - 1 : un
        ab, bc, ca = conv(U, B, n), conv(B, C, n), conv(C, U, n)
        AB[n+1], BC[n+1], CA[n+1] = ab, bc, ca
        ABC[n+1] = conv(AB, C, n)
        VV[n+1] = conv(V, V, n)
        G[n+1] = ab + bc + ca
        L[n+1] = conv(G, VV, n)
        QAB[n+1] = conv(q, AB, n) + conv(H, ABC, n)
        HABC[n+1] = conv(QAB, V, n)
        AB2[n+1], BC2[n+1], CA2[n+1] = conv(AB, AB, n), conv(BC, BC, n), conv(CA, CA, n)
        K[n+1] = 2 * conv(QQ, ABC, n)
        t = conv(QQ, L, n) - 2 * conv(q, HABC, n) +
            2 * (α * conv(ABC, ABC, n) + β * conv(Z, BC2, n) + γ * conv(Z1, CA2, n) + δ * conv(q, AB2, n))
        n > 0 && (t -= conv(K, W, n, 1))
        w = W[n+1] = t / lead
        V[n+2] = w / (n + 1)
        U[n+2] = V[n+1] / (n + 1)
    end
    return U
end
hazard(::Equation{6}, u, z) = max(abs(u), 1 / abs(u), 1 / abs(u - 1), 1 / abs(u - z))
# K = q u′²/(2u(u-1)(u-z)) - (αu - βz/u - γ(z-1)/(u-1) - δq/(u-z))/q, with q = z(z-1), is regular but where u = z, and
# K - u′/(u-z) is regular but at the poles of u, where its residue is 1.
function density(e::Equation{6}, z, u, v)
    α, β, γ, δ = e.parameters
    q = z * (z - 1)
    return q * v^2 / (2u * (u - 1) * (u - z)) - (α * u - β * z / u - γ * (z - 1) / (u - 1)) / q + δ / (u - z) - v / (u - z)
end

"A node of a path on the surface: the series in z about λ(τ)."
struct Place
    τ::Number
    node::Node
end
place(e::Equation{6}, τ, u, v) = Place(τ, node(e, first(lambda(τ)), u, v))
# Whether the segment from τ stays where the series is valid
inside(p::Place, τ) = all(s -> abs(first(lambda(p.τ + s * (τ - p.τ))) - p.node.ζ) <= p.node.reach, (1, 0.5, 0.75, 0.25))
state(p::Place, τ) = (inside(p, τ) || error("$τ is out of reach."); horner(p.node.U, first(lambda(τ)) - p.node.ζ))
function walk(e::Equation{6}, p::Place, target; path=nothing)
    for _ in 1:10^5
        d = ComplexF64(target - p.τ)
        inside(p, target) && return p
        speed = Float64(abs(last(lambda(p.τ))))
        best = nothing
        for θ in (0, 1, -1, 2, -2) .* (π / 8)
            h = min(abs(d), 0.3 * Float64(imag(p.τ)), p.node.reach / speed)
            while !inside(p, p.τ + h * d / abs(d) * cis(θ))
                h /= 1.3
            end
            τ = p.τ + h * d / abs(d) * cis(θ)
            z = first(lambda(τ))
            u, v = horner(p.node.U, z - p.node.ζ)
            g = Float64(hazard(e, u, z)) * (1 + 0.1abs(θ)) * abs(d) / h
            (isnothing(best) || g < best[1]) && (best = (g, τ, z, u, v))
        end
        _, τ, z, u, v = best
        p = Place(τ, node(e, z, u, v))
        isnothing(path) || push!(path, p)
    end
    error("No path leads to $target.")
end
"The integral of the density over 2πi along the segment from `a` to `b` in τ, and the last place."
function integral(e::Equation{6}, p::Place, a, b; points)
    x, w = points
    s = zero(Number)
    at = a
    while at != b
        u, v = state(p, at)
        p = place(e, at, u, v)
        h = b - at
        while !inside(p, at + h)
            h /= 1.5
        end
        for i in eachindex(x)
            τ = at + h * x[i]
            z, dz = lambda(τ)
            u, v = horner(p.node.U, z - p.node.ζ)
            s += h * w[i] * density(e, z, u, v) * dz
        end
        at = h == b - at ? b : at + h
    end
    return s / (2 * big(π) * im), p
end
"The same solution seen from the sheet after one more loop: k = ±1 about 0, ±2 about 1."
cross(p::Place, k) = Place(abs(k) == 1 ? p.τ - 2sign(k) : p.τ / (1 + 2sign(k) * p.τ), p.node)
"The pole of u next to `τ`, in τ."
function pole(e::Equation{6}, p::Place, τ, distance)
    z, dz = lambda(τ)
    x = z
    for d in distance ./ (1, 4, 16, 64)
        s = τ + d * cis(Float64(angle(p.τ - τ)))
        u, v = state(walk(e, p, s), s)
        x, converges = zero_of_inverse(node(e, first(lambda(s)), u, v), z)
        converges && break
    end
    return τ + (x - z) / dz
end
end
