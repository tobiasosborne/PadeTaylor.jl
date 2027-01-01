# The half-integer recurrence and the bent integration contour are
# derived in waves.md. The two leading harmonics are independent.
export pii_waves, pii_wave_state

"""
    pii_waves(s; ray=0)

Two complex leading Fourier coefficients of the PII oscillator from
the multipliers s. The ray is z=−ω x, ω=exp(2πi ray/3), x>0.
The chosen logarithm requires 1+s₀s₁ off the negative real axis
after rotating the marking. See waves.md for the connection formula.
"""
function pii_waves(s;ray::Integer=0)
    a,c = ntuple(j->s[mod1(j-2ray,3)],2)
    K,p = parent(a),_pi(a)
    i = K(im)
    ξ = 1+a*c
    real(ξ)>0 || !Nemo.contains_zero(imag(ξ)) ||
        throw(DomainError(ξ,"The wave logarithm meets its cut"))
    b = -log(ξ)/(2p)
    ψ = 3b*log(parent(p)(2))+p/4
    h = exp(p*b/2)/(2sqrt(p))
    plus = -a*h*exp(-i*ψ)*Nemo.gamma(1+i*b)
    minus = c*h*exp(i*ψ)*Nemo.gamma(1-i*b)
    return (;plus,minus,b,ray=mod(ray,3))
end

function _wave_rows(u,v,α,N,step)
    K = parent(u)
    R,Z = Nemo.polynomial_ring(K,"Z";cached=false)
    b,i = 2u*v,K(im)
    P = [v+u*Z^2]
    S = [P[1]^2]
    shift(n) = 2÷step*n+1
    coeff(n,k) = n<0 || abs(k)>shift(n) ? zero(u) : Nemo.coeff(P[n+1],k+shift(n))
    function forcing(n,k,cube)
        a = (n-step)//step+i*k*b
        return -2i*k*a*coeff(n-step,k)+(a*(a-1)+K(5//36))*coeff(n-2step,k)-
            4Nemo.coeff(cube,k+shift(n))/3
    end
    for n in 1:N
        if n<step
            p = α*sqrt(K(2//3))*Z^2
        else
            cube = sum(S[j+1]*P[n-step-j+1] for j in 0:n-step)
            p = zero(R)
            for k in -shift(n):2:shift(n)
                abs(k)==1 && continue
                Nemo.setcoeff!(p,k+shift(n),forcing(n,k,cube)/(k^2-1))
            end
        end
        push!(P,p)
        inner = sum((P[j+1]*P[n-j+1] for j in 1:n-1);init=zero(R))
        if n%step==0
            low = inner+2p*P[1]
            cubic = low*P[1]+sum(S[j+1]*P[n-j+1] for j in 0:n-1)
            f,g = forcing(n+step,1,cubic),forcing(n+step,-1,cubic)
            m = n÷step
            plus = ((2b-2i*m)*f-4u^2*g)/(4m^2)
            minus = ((2b+2i*m)*g-4v^2*f)/(4m^2)
            Nemo.setcoeff!(p,shift(n)+1,plus)
            Nemo.setcoeff!(p,shift(n)-1,minus)
        end
        push!(S,inner+2p*P[1])
    end
    return P
end

function _wave_tail(P,b,T,step)
    K = parent(b)
    i,N = K(im),length(P)-1
    φ = T-b*log(3T/2)
    S = real(T)
    τ = S-abs(b)
    δ = (abs(imag(T))+abs(b))/abs(T)
    τ>0 && δ<1 || throw(DomainError(T,"Too close to the edge of the wave chart"))
    κ = -abs(b)*log1p(-δ)
    W,V = zero(b),zero(b)
    A = [zero(S) for _ in 0:N]
    h = 2÷step
    E = [exp(i*k*φ) for k in -h*N-1:h*N+1]
    F = [abs(E[k+h*N+2])*exp(abs(k)*κ) for k in -h*N-1:h*N+1]
    for n in 0:N
        m = n//step
        r = sqrt(T)^(h*n)
        rmin = sqrt(τ)^(h*n)
        for k in -h*n-1:2:h*n+1
            a = Nemo.coeff(P[n+1],k+h*n+1)
            A[n+1] += abs(a)*F[k+h*N+2]/rmin
            term = a*E[k+h*N+2]/r
            W += term
            V += term*(i*k-(m+i*k*b)/T)
        end
    end
    M(n) = n//step+(h*n+1)*abs(b)
    B = sum(2*(h*n+1)*M(n)*A[n+1] for n in N+1-step:N)
    for n in max(0,N+1-2step):N
        B += (M(n)*M(n+step)+one(S)*5/36)*A[n+1]/τ
    end
    suffix = reverse(cumsum(reverse(A)))
    for j in 0:N, k in 0:N
        B += 4A[j+1]*A[k+1]*suffix[max(N+1-step-j-k,0)+1]/3
    end
    λ = (N+1-step)//step
    λ>abs(imag(b)) || throw(DomainError(b,"Insufficient decay order"))
    weight = (S+abs(b))/(τ*(λ-abs(imag(b))))
    B *= weight
    2weight*(4*(sum(A)+2B)^2+5/(36τ)) < 1 ||
        throw(DomainError(T,"Increase |z| or change the asymptotic order"))
    return _widen(W,2B),_widen(V,2B)
end

"""
    pii_wave_state(e, x, waves; order=48, bits=256)

Enclosed q and dq/dz at z = −ω x, |arg x| < π/3, with the two complex Fourier
coefficients of `pii_waves`. The tail includes the inhomogeneous term.
"""
function pii_wave_state(e::Equation{2},x,waves;order=48,bits=256)
    K = Nemo.AcbField(bits)
    X = K(x)
    real(X)>0 && real(X*sqrt(X))>0 && order>=1 || throw(DomainError((x,order)))
    u,v = K(waves.plus),K(waves.minus)
    α = K(only(parameters(e)))
    step = iszero(α) ? 1 : 2
    P = _wave_rows(u,v,α,step*order,step)
    W,V = _wave_tail(P,2u*v,2X*sqrt(X)/3,step)
    root = sqrt(sqrt(X))
    ω = exp(2K(im)*_pi(u)*waves.ray/3)
    return (;z=-ω*X,value=W/(root*ω),derivative=ω*(W/(4X*root)-root*V))
end
