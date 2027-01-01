export AiryRule, airy_determinant, airy_crossing, airy_occupations, airy_count, enclose_crossing

"""
    AiryRule(n)

An n-point Gauss–Legendre rule on [0,1] with nodes and square roots of
weights enclosed at the current Arb precision. Reuse across cuts and energies.
"""
struct AiryRule
    nodes::Vector{Arb}
    weights::Vector{Arb}
    function AiryRule(n::Integer)
        n >= 2 || throw(ArgumentError("Use at least two Gauss nodes."))
        x, w = [Arb() for _ in 1:n], [Arb() for _ in 1:n]
        for j in 1:n
            Arblib.hypgeom_legendre_p_ui_root!(x[j], w[j], UInt(n), UInt(j-1))
            x[j] = (1 - x[j])/2
            w[j] = sqrt(w[j]/2)
        end
        return new(x, w)
    end
end

# The integral over r >= 0 of Ai(x+r)Ai(y+r) is a boundary
# Wronskian. On the diagonal use its limit. No Painlevé data enter.
function _airy_matrix(s, span, rule::AiryRule)
    n = length(rule.nodes)
    a = s isa Real ? Arb(s) : Acb(s)
    T = typeof(a)
    M = T === Arb ? ArbMatrix : AcbMatrix
    l = Arb(span)
    isfinite(a) && isfinite(l) && l > 0 || throw(ArgumentError("Use a finite cut and a positive length."))
    x = a .+ l .* rule.nodes
    w = sqrt(l) .* rule.weights
    A, B = Vector{T}(undef, n), Vector{T}(undef, n)
    K = M(n,n)
    bi, bp, t = T(), T(), T()
    for i in 1:n
        ai, ap = T(), T()
        Arblib.hypgeom_airy!(ai, ap, bi, bp, x[i])
        A[i], B[i] = ai*w[i], ap*w[i]
        K[i,i] = B[i]^2 - x[i]*A[i]^2
        for j in 1:i-1
            r = ref(K,i,j)
            Arblib.mul!(r, A[i], B[j])
            Arblib.submul!(r, B[i], A[j])
            Arblib.sub!(t, x[i], x[j])
            Arblib.div!(r, r, t)
            K[j,i] = r
        end
    end
    return K, M(A)
end

function _minus_threshold!(K, t)
    for i in axes(K,1)
        K[i,i] = K[i,i] - t
    end
    return K
end

"""
    airy_determinant(E, s; rule=AiryRule(88), span=18-real(s))

Gauss–Legendre Nyström determinant for `det(I-(1+exp(E))K_s)` on the
horizontal contour from s to s+span, also for complex s. The returned ball
accounts for arithmetic on the **finite matrix**. For bounds on the
continuum spectrum see [`airy_count`](@ref).
"""
function airy_determinant(E::Real, s; rule=AiryRule(88), span=18-real(s))
    K, _ = _airy_matrix(s, span, rule)
    a = 1 + exp(Arb(E))
    _minus_threshold!(K, inv(a))
    d = eltype(K)()
    Arblib.det!(d, K)
    return d * (-a)^size(K,1)
end

# In translated coordinates K_s' = -Ai_s ⊗ Ai_s even on a finite
# interval of fixed length. Jacobi's formula gives D/D' with one solve.
function _airy_newton(t, s, span, rule)
    K, v = _airy_matrix(s, span, rule)
    _minus_threshold!(K, t)
    y = similar(v)
    Arblib.approx_solve!(y, K, v) == 1 || error("Singular Nyström solve. Increase precision.")
    return inv(sum(v[i,1]*y[i,1] for i in axes(v,1)))
end

"""
    airy_crossing(E, seed; rule=AiryRule(88), span=18-real(seed), steps=4)

Refine a simple zero of the finite Nyström determinant by Newton's method.
The seed and E may be real or complex. The span is held fixed during iteration.
Check the returned estimate by changing the quadrature or, on the real
line, with [`enclose_crossing`](@ref).
"""
function airy_crossing(E::Number, seed; rule=AiryRule(88), span=18-real(seed), steps::Integer=4)
    isfinite(E) && steps > 0 || throw(ArgumentError("Use finite E and positive steps."))
    seed = E isa Real ? seed : complex(seed)
    t = inv(1 + exp(E isa Real ? Arb(E) : Acb(E)))
    T = seed isa Real ? Arb : Acb
    s = T(seed)
    for j in 1:steps
        s = Arblib.midpoint(T, s + _airy_newton(t, s, span, rule))
        isfinite(s) || error("Nonfinite Newton step. Increase precision or improve the seed.")
    end
    return s
end

"""
    airy_occupations(s; rule=AiryRule(64), span=16-s)

Numerical occupations at a real cut, largest first. The eigensolve is in
double precision. Use [`airy_count`](@ref) to resolve threshold comparisons.
"""
function airy_occupations(s::Real; rule=AiryRule(64), span=16-s)
    K, _ = _airy_matrix(s, span, rule)
    return reverse!(eigvals(Symmetric(Float64.(K))))
end

# Use the Gram operator on L²(0,∞): B_s = ∫_s^∞ v_x ⊗ v_x dx where
# v_x(r) = Ai(x+r). This has the same nonzero spectrum as K_s, while
# the quadrature sum has exactly the spectrum of the Nyström matrix
# (apart from zeros). Bound their difference in trace norm.
#
# The Airy contour c+iR, c>0, gives by a real Gaussian integral
#   |Ai(z)| ≤ exp(c³/3 - c Re z + (Im z)²/(4c)) / (2√(πc)).
# After squaring and integrating over r this bounds ||v_z||²,
# the trace norm of the analytic *bilinear* rank-one continuation.
function _airy_quadrature_error(s::Arb, b::Arb, n)
    b > 0 && b > s || throw(ArgumentError("Integrate to a positive endpoint above the cut."))
    π₀ = Arb(π)
    tail = exp(-4b*sqrt(b)/3)/(16π₀*b*sqrt(b)) # c = √b on [b,∞)
    a, m = (b-s)/2, (b+s)/2
    # On a Bernstein ellipse z=m+X cos(t)+iY sin(t), maximize
    # -2cX u + q(1-u²) over |u|≤1. Any c>0 and ρ>1 suffice, so take
    # the best of a grid, found in double precision.
    function parts(c, ρ, a, m)
        X, Y = a*(ρ+inv(ρ))/2, a*(ρ-inv(ρ))/2
        q = Y^2/(2c)
        u = min(c*X/q, one(q))
        return 2c^3/3-2c*m+2c*X*u+q*(1-u^2), 8oftype(q, π)*c^2
    end
    function size(c, ρ)
        e, d = parts(c, ρ, Float64(a), Float64(m))
        return e - log(d) - 2n*log(ρ) - log(1-inv(ρ))
    end
    c, ρ = argmin(x -> size(x...), Iterators.product(2.0 .^ (-4:0.25:3), 1 .+ 2.0 .^ (-7:0.125:2)))
    c, ρ = Arb(c), Arb(ρ)
    e, d = parts(c, ρ, a, m)
    M = exp(e)/d
    # Chebyshev coefficients ≤ 2M ρ^-j. Positive weights sum to
    # the interval length, and Gauss integrates through degree 2n-1.
    quadrature = 4(b-s)*M*ρ^(-2n)/(1-inv(ρ))
    return Arblib.ubound(Arb, tail + quadrature)
end

# A floating orthogonal change of basis is only a proposal. Verify the
# inertia of the *congruence* with interval elimination. No row swaps
# means the LU pivots are the diagonal of an LDLᵀ decomposition.
# Nonzero pivots also prove that the proposed basis is nonsingular.
function _positive_inertia(M::ArbMatrix)
    n = size(M,1)
    F = eigen(Symmetric(Float64.(M)))
    Q = ArbMatrix(F.vectors[:,sortperm(abs.(F.values); rev=true)])
    Qt = Arblib.transpose!(similar(Q), Q)
    H = Qt*(M*Q)
    perm = Vector{Int}(undef, n)
    Arblib.lu!(perm, H, H, precision(H)) == 1 && all(i -> perm[i] == i-1, 1:n) ||
        error("Unresolved threshold. Increase precision, Gauss order or endpoint.")
    count = 0
    for i in 1:n
        d = ref(H,i,i)
        (d > 0 || d < 0) || error("Indeterminate pivot.")
        count += d > 0
    end
    return count
end

"""
    airy_count(E, s; n=96, endpoint=18)

Certify the number of continuum Airy occupations strictly above
`1/(1+exp(E))` at a real cut. The proof uses a trace-norm bound for
Gauss quadrature and the omitted tail, hence an eigenvalue error by
min–max. Interval inertia must give the same answer for all thresholds
in the resulting interval. Fails explicitly if the cut is unresolved.
"""
function airy_count(E::Real, s::Real; n::Integer=96, endpoint::Real=18)
    return _airy_count(Arb(E), Arb(s), AiryRule(n), Arb(endpoint))
end
function _airy_count(E, s, rule, b)
    δ = _airy_quadrature_error(s, b, length(rule.nodes))
    threshold = Arblib.add_error(inv(1 + exp(E)), δ)
    threshold > 0 || error("Unresolved threshold. Increase Gauss order or endpoint.")
    G, _ = _airy_matrix(s, b-s, rule)
    return _positive_inertia(_minus_threshold!(G, threshold))
end

"""
    enclose_crossing(E, p; radius=1//big(10)^32, n=96, endpoint=18)

Prove that exactly one level crosses the threshold between p-radius
and p+radius. Returns the interval and the (one-based) level counted
from the right. Monotonicity of the Airy compression and analyticity
of its Fredholm determinant exclude a repeated crossing or a plateau.
The identification with a PII pole uses the Tracy–Widom identity.
"""
function enclose_crossing(E::Real, p::Real; radius=1//big(10)^32, n::Integer=96, endpoint::Real=18)
    isfinite(p) && isfinite(E) && isfinite(radius) && radius > 0 ||
        throw(ArgumentError("Supply finite E, p and a positive finite radius."))
    a, x, r, b = Arb(E), Arb(p), Arb(radius), Arb(endpoint)
    rule = AiryRule(n)
    left = _airy_count(a, x-r, rule, b)
    right = _airy_count(a, x+r, rule, b)
    left == right + 1 || error("Expected one crossing, found $(left-right).")
    interval = Ball{BigFloat}(Arblib.getinterval(BigFloat, Arblib.add_error(x,r))...)
    return (; level=left, interval, left, right)
end
