# The two residual bounds and the coefficient recurrence are derived in bounds.md.
# Matrices are row-major tuples. Coefficient arrays start at the constant term.
import Nemo
const _AC = Nemo.AcbFieldElem
_eye(a) = (one(a), zero(a), zero(a), one(a))
_sl(a, b, c) = (a, b, c, -a)
_mul((a,b,c,d), (e,f,g,h)) = (a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h)
_act((a,b,c,d), (x,y)) = (a*x+b*y, c*x+d*y)
_wedge((x,y), (u,v)) = x*v-y*u
_size1(A) = sum(abs, A)
_mid(z::_AC) = parent(z)(Nemo.midpoint(real(z)), Nemo.midpoint(imag(z)))
_widen(z::_AC, e) = parent(z)(Nemo.ball(real(z), e), Nemo.ball(imag(z), e))
_pi(z::_AC) = Nemo.const_pi(parent(real(z)))

# λ^(r-1) C(1/λ)/D(1/λ), in the leading eigenbasis. The phases are
# derived for each pair. The coefficients through r cancel algebraically.
function _defect(C, D, B, H, k, r)
    t = zero.(H[1])
    n = length(H) - 1
    for i in max(0,k-n):min(k,length(C)-1)
        t = t .+ _mul(C[i+1], H[k-i+1])
    end
    for i in max(0,k-n):min(k,length(B)-1)
        b = B[i+1]
        t = t .- (b,-b,b,-b) .* H[k-i+1]
    end
    for i in max(0,k-r-n):min(k-r-1,length(D)-1)
        t = t .+ ((k-r-i)*D[i+1]) .* H[k-r-i+1]
    end
    return t
end

function _formal(C, D, b, n)
    r = length(b)-1
    B = fill(zero(b[1]), length(b)+length(D)-1)
    for i in eachindex(b), j in eachindex(D)
        B[i+j-1] += b[i]*D[j]
    end
    f = inv(2b[1])
    Z = zero(f)
    H = [_eye(f)]
    local F
    for k in 1:n+r
        t = _defect(C, D, B, H, k, r)
        term = (Z,-f*t[2],f*t[3],Z)
        push!(H, k <= r ? term : _mid.(term))
        k == r && (F = copy(H))
        if k > r
            m = k-r
            a, d = _mid(-t[1]/m), _mid(-t[4]/m)
            for i in 0:r
                h = H[m+i+1] .+ F[i+1] .* (a,d,a,d)
                H[m+i+1] = m+i <= r ? h : _mid.(h)
            end
        end
    end
    E = [_defect(C,D,B,H,k,r) for k in r+1:length(H)+max(length(C),length(B))-2]
    return H, E
end

function _exterior(C, D, b; bits, radius=nothing, order=ceil(Int, 0.62bits))
    r = length(b)-1
    H, E = _formal(C,D,b,r*order)
    R = parent(real(b[1]))(isnothing(radius) ?
        (r*0.49bits/Float64(abs(b[1])))^(1/r) : radius)
    R > 0 || throw(DomainError(R))
    d = one(R)
    for i in 2:length(D)
        d -= abs(D[i])/R^(i-1)
    end
    d > 0 || throw(DomainError(R, "Increase exterior radius to clear the finite poles"))
    h = sum(_size1(H[i])/R^(i-1) for i in eachindex(H))
    e = sum(_size1(E[i])/(i*R^i) for i in eachindex(E))/d
    h*e < 1 || throw(DomainError(h*e, "Increase exterior radius for an invertible frame"))
    return (; H, R, b, error=h*expm1(h*e/(1-h*e)))
end

# angle in half turns, lifted. sign +1 takes column one and -1 column two.
function _recessive(chart, angle, sign)
    (; H,R,b,error) = chart
    r = length(b)-1
    θ = _pi(b[1])*angle
    w = exp(parent(b[1])(zero(θ),θ))
    λ = w*R
    g = -sign*real(b[1]*w^r)
    g > sum(abs(b[i])/R^(i-1) for i in 2:r+1) ||
        throw(DomainError(λ, "The ray is not yet recessive, increase radius or change ray"))
    logλ = parent(λ)(log(R), θ)
    φ = b[end]*logλ + sum(b[i]*λ^(r-i+1)/(r-i+1) for i in 1:r)
    f = exp(sign*φ)
    col = sign == 1 ? (1,3) : (2,4)
    y = map(col) do j
        h = H[end][j]
        for k in length(H)-1:-1:1
            h = h/λ + H[k][j]
        end
        f*_widen(h,error)
    end
    return λ, y, logλ
end

# Transfer along t=0..1 for D Y_t = N Y. Work out the few nonzero
# coefficients of NP-DP′ past the computed jet.
function _step(N, D, degree)
    d = abs(D[1])
    for i in 2:length(D)
        d -= abs(D[i])
    end
    d > 0 || throw(DomainError(d, "Spectral step does not clear a singularity"))
    P = [_eye(D[1])]
    V = P[1]
    err = zero(d)
    for k in 0:degree+max(length(N)-1,length(D)-2)
        t = zero.(V)
        for i in max(0,k-degree):min(k,length(N)-1)
            t = t .+ _mul(N[i+1], P[k-i+1])
        end
        for i in max(1,k-degree+1):min(k,length(D)-1)
            t = t .- ((k-i+1)*D[i+1]) .* P[k-i+2]
        end
        if k < degree
            push!(P,t ./ ((k+1)*D[1]))
            V = V .+ P[end]
        else
            err += _size1(t)/(k+1)
        end
    end
    err *= exp(sum(_size1,N)/d)/d
    return _widen.(V,err)
end

# A(λ) = Σ Pₖ λᵏ + Σ Bᵢ/(λ-aᵢ) + Σ Cᵢ/(λ-aᵢ)².
# Clear finite poles locally. The step selector is only a cost heuristic.
function _local_pair(P, poles, c, ℓ)
    N = [sum((binomial(k,j)*c^(k-j)*ℓ^(j+1))*P[k+1][i] for k in j:length(P)-1)
         for i in 1:4, j in 0:length(P)-1]
    V = [ntuple(i -> N[i,j],4) for j in axes(N,2)]
    D = [one(c)]
    for (a,B,C) in poles
        for (i,U) in enumerate(isnothing(C) ? (B,) : (B,C))
            s = c-a
            V = [((k<=length(V) ? s .* V[k] : zero.(B)) .+
                  (k>1 ? ℓ .* V[k-1] : zero.(B)) .+
                  (k<=length(D) ? (ℓ*D[k]) .* U : zero.(B))) for k in 1:length(V)+1]
            if i == 1 && !isnothing(C)
                # The second multiplication must use the original denominator.
                continue
            end
            for _ in 1:(isnothing(C) ? 1 : 2)
                D = [(k<=length(D) ? s*D[k] : zero(s)) +
                     (k>1 ? ℓ*D[k-1] : zero(s)) for k in 1:length(D)+1]
            end
        end
    end
    return V, D
end

function _transfer(P, poles, start, stop; degree=112)
    M = _eye(start)
    # Choose the subdivision with ordinary floats, enclose every node afresh.
    t = 0.0
    for _ in 1:10000
        c = t == 0 ? start : start+(stop-start)*t
        L = Float64(abs(stop-start))
        iszero(L) && start == stop && return M
        size = sum(Float64(_size1(P[i]))*Float64(abs(c))^(i-1) for i in eachindex(P))
        h = Inf
        for (a,B,C) in poles
            s = Float64(abs(c-a))
            size += Float64(_size1(B))/s + (isnothing(C) ? 0 : Float64(_size1(C))/s^2)
            h = min(h, 0.18s)
        end
        dt = min(h, degree/(10size), isempty(poles) ? 1.0 : Inf)/L
        t1 = min(1.0,t+dt)
        t1 > t || throw(DomainError(c, "Singular spectral path"))
        # A long final step towards the origin can have huge Taylor
        # coefficients even though its transfer is small.
        local N,D
        while true
            dest = t1 == 1 ? stop : start+(stop-start)*t1
            N,D = _local_pair(P,poles,c,dest-c)
            d = Float64(abs(D[1])) - sum(x->Float64(abs(x)),D[2:end];init=0.0)
            d > 0 && Float64(sum(_size1,N)) < d*degree/9 && break
            t1 = (t+t1)/2
            t1 > t || throw(DomainError(c, "Unresolved spectral step"))
        end
        M = _mul(_step(N,D,degree),M)
        t1 == 1 && return M
        t = t1
    end
    error("Too many spectral steps")
end
