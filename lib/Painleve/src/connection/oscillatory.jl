# The coefficient equations and Volterra tail are in oscillatory.md.
export pii_oscillatory

# Row n stores harmonic k at degree k+2n+1. In a cubic product of
# total order n-1 the three shifts already add to the required 2n+1.
function _fourier_rows(d,N)
    K = parent(d)
    R,Z = Nemo.polynomial_ring(K,"Z";cached=false)
    b,i = d^2/2,K(im)
    P = [(d/2)*(1+Z^2)]
    S = [P[1]^2]
    coeff(n,k) = abs(k)>2n+1 ? zero(d) : Nemo.coeff(P[n+1],k+2n+1)
    function forcing(n,k,cube)
        a = n-1+i*k*b
        return -2i*k*a*coeff(n-1,k)+(a*(a-1)+K(5//36))*coeff(n-2,k)-
            4Nemo.coeff(cube,k+2n+1)/3
    end
    for n in 1:N
        cube = sum(S[j+1]*P[n-j] for j in 0:n-1)
        p = zero(R)
        for k in -2n-1:2:2n+1
            abs(k)==1 && continue
            Nemo.setcoeff!(p,k+2n+1,forcing(n,k,cube)/(k^2-1))
        end
        push!(P,p)
        # Exclude both unknown resonances from the next cubic.
        inner = sum((P[j+1]*P[n-j+1] for j in 1:n-1);init=zero(R))
        low = inner+2p*P[1]
        cubic = low*P[1]+sum(S[j+1]*P[n-j+1] for j in 0:n-1)
        f,g = forcing(n+1,1,cubic),forcing(n+1,-1,cubic)
        plus = ((d^2-2i*n)*f-d^2*g)/(4n^2)
        minus = ((d^2+2i*n)*g-d^2*f)/(4n^2)
        Nemo.setcoeff!(p,2n+2,plus)
        Nemo.setcoeff!(p,2n,minus)
        push!(S,inner+2p*P[1])
    end
    return P
end

function _oscillation(P,d,φ,T)
    K = parent(d)
    i,b,N = K(im),d^2/2,length(P)-1
    W,V = zero(d),zero(d)
    A = [zero(T) for _ in 0:N]
    for n in 0:N, k in -2n-1:2:2n+1
        a = Nemo.coeff(P[n+1],k+2n+1)/T^n
        A[n+1] += abs(a)
        term = a*exp(i*k*φ)
        W += term
        V += term*(i*k-(n+i*k*b)/T)
    end
    M(n) = n+(2n+1)*abs(b)
    B = 2*(2N+1)*M(N)*A[N+1]
    for n in N-1:N
        B += (M(n)*M(n+1)+one(T)*5/36)*A[n+1]/T
    end
    # Positive suffix sums avoid cancelling the entire computed part.
    suffix = reverse(cumsum(reverse(A)))
    for j in 0:N, k in 0:N
        B += 4A[j+1]*A[k+1]*suffix[max(N-j-k,0)+1]/3
    end
    B /= N
    2*(4*(sum(A)+2B)^2+5/(36T)) < N ||
        throw(DomainError(T,"Increase |z| or change the asymptotic order"))
    return _widen(W,2B),_widen(V,2B)
end

"""
    pii_oscillatory(z, d, phase; order=48, bits=256)

Enclose (q,q′) on the negative real ray for the PII(0) solution
with the two real parameters in the cosine convention of
`ablowitz_segur_connection`. Includes both truncation and rounding via an integral
bound on the nonlinear residual. See src/connection/oscillatory.md.
"""
function pii_oscillatory(z,d,phase;order=48,bits=256)
    R,K = Nemo.ArbField(bits),Nemo.AcbField(bits)
    x = -R(z)
    x > 0 && order >= 1 || throw(DomainError((z,order),"Need z < 0 and positive order"))
    t = 2x*sqrt(x)/3
    a = K(R(d))
    φ = t-3R(d)^2*log(x)/4+R(phase)
    W,V = _oscillation(_fourier_rows(a,order),a,φ,t)
    root = sqrt(sqrt(x))
    return (;value=real(W)/root,derivative=real(W)/(4x*root)-root*real(V))
end

export pii_left

"""
    pii_left(s)

Amplitude and cosine phase of a real PII(0) solution at negative
infinity from the three Arb multipliers `s=stokes(PII(0),...)`.
Requires the oscillatory regime 0 < |s[1]| < 1 and real initial data.
Use with `pii_oscillatory`. The phase is defined modulo 2π.
See https://arxiv.org/abs/1502.03402 (1.18).
"""
function pii_left(s)
    a = s[1]
    K = parent(a)
    p = _pi(a)
    0 < abs(a) < 1 || throw(DomainError(a,"Need the oscillatory regime"))
    Nemo.contains_zero(a+conj(s[2])) && Nemo.contains_zero(real(s[3])) ||
        throw(DomainError(s,"Expected real PII(0) data"))
    d2 = -log1p(-abs(a)^2)/p
    # In the conventional alternating shear gauge s₁ = −i s[2].
    w = -K(im)*s[2]
    phase = -3d2*log(parent(p)(2))/2 + imag(Nemo.lgamma(K(im)*d2/2)) - p/4 - angle(w)
    return (; d=sqrt(d2), phase)
end
