# The rotated base and the exponentially small term have distinct
# enclosures. See kapaev.md for their normalizations and proofs.
export pi_tronquee_ray

function _positive_base(K,t,N)
    a = 4one(t)/25
    h = [-a]
    for j in 2:N
        push!(h,(4(j-1)^2-a)*h[j-1]-sum(h[i]*h[j-i] for i in 1:j-1)/2)
    end
    u = [h[j]/t^(2j) for j in 1:N]
    L = sum(abs,u)+9/(100t^2)
    B = abs((4N^2-a)*u[N])/t^2
    for j in 1:N, k in N+1-j:N
        B += abs(u[j]*u[k])/2
    end
    M = 4t*B
    4t*(L+M) < 1 || throw(DomainError(t,"Inconclusive PI base tail"))
    y = _widen(K(1+sum(u)),M)
    dy = _widen(K(-sum(2j*u[j] for j in 1:N)/t),(1+1/(2t))*M)
    return (; h,u,M,y,dy)
end

function _exponential_term(base,t,k,C,J)
    (;h,u,M) = base
    N = length(h)
    a = 9one(t)/100
    f = [one(t)]
    for n in 1:J
        v = (n*(n-1)+a)*f[n]
        for j in 1:min(N,(n+1)÷2)
            v -= h[j]*f[n+2-2j]
        end
        push!(f,-v/(2n))
    end
    w = [f[j+1]/t^j for j in 0:J]
    W = sum(abs,w)
    S = abs((J*(J+1)+a)*w[end])/((J+1)*t)
    for j in 1:N, n in max(0,J+2-2j):J
        S += abs(u[j]*w[n+1])*t/(2j+n-1)
    end
    H = M*t/(2N)
    G = abs(C)*sqrt(6k/t)*exp(-t)/2
    A = H+a/t+sum(abs(u[j])*t/(2j-1) for j in 1:N)
    D = S+H*W+G*W^2
    A+2G*(W+D) < 1 || throw(DomainError(t,"Inconclusive PI exponential tail"))
    K = parent(C)
    return _widen(K(sum(w)),D),_widen(K(-sum(j*w[j+1] for j in 1:J)/t),2D)
end

"""
    pi_tronquee_ray(z, s; bits=256, order, degree)

PI on the negative real ray with s₀=0 and s₋₁=s (entries 1 and 5
of `stokes`). Return enclosed value and z derivative, the correction
to the rotated tritronquée s=0 and its derivative, and the leading
Kapaev exponential. The correction retains relative accuracy even
where the absolute error of the base exceeds it. See kapaev.md.
"""
function pi_tronquee_ray(z,s;bits=256,order=nothing,degree=nothing)
    R,K = Nemo.ArbField(bits),Nemo.AcbField(bits)
    x = -R(z)
    x > 0 || throw(DomainError(z,"Use negative real z"))
    k = 4sqrt(sqrt(R(24)))/5
    t = k*x*sqrt(sqrt(x))
    N = isnothing(order) ? max(1,min(bits,round(Int,Float64(t)/2))) : order
    J = isnothing(degree) ? 2N : degree
    N > 0 && J > 0 || throw(ArgumentError("Use positive orders"))
    base = _positive_base(K,t,N)
    C = K(s)/(sqrt(Nemo.const_pi(R))*2*sqrt(sqrt(sqrt(R(24)))))
    f,df = _exponential_term(base,t,k,C,J)
    leading = C*exp(-t)/sqrt(sqrt(sqrt(x)))
    slope = 5t/(4x)
    correction = leading*f
    change = leading*((slope+1/(8x))*f-slope*df)
    value = K(sqrt(x/6)*base.y)+correction
    derivative = change-K(sqrt(x/6)*(base.y/(2x)+slope*base.dy))
    return (;value,derivative,correction,correction_derivative=change,leading)
end
