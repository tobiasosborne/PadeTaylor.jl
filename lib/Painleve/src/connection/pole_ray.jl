# A regular chart even at the real poles. See pole_ray.md.
export pii_pole_parameters, pii_pole_ray

"""
    pii_pole_parameters(s)

The phase and logarithmic coefficient of the pole-bearing end at −∞
from the multipliers of a real PII(0) solution, |s[2]|>1. Use with
`pii_pole_ray`.
"""
function pii_pole_parameters(s)
    a = s[2]
    K = parent(a)
    abs(a)>1 || throw(DomainError(a,"Need |s[2]|>1"))
    Nemo.contains_zero(s[1]+conj(a)) && Nemo.contains_zero(real(s[3])) ||
        throw(DomainError(s,"Expected real PII(0) data"))
    b = log(abs(a)^2-1)/(2*_pi(a))
    phase = -imag(Nemo.lgamma(K(1//2)+K(im)*b))-angle(-K(im)*a)
    return (; b,phase)
end

# Odd harmonics in W,U are stored at k+2n+1, even ones in H at k+2n.
_product_row(A,B,n) = sum(A[j+1]*B[n-j+1] for j in 0:n)

function _pole_rows(b,N)
    K = parent(b)
    ring,Z = Nemo.polynomial_ring(K,"Z";cached=false)
    i = K(im)
    W,U,H = [(1-Z^2)*(i/2)],[(1+Z^2)*K(1//2)],[ring(-2b)]
    square,cube,A,B,C,D = ntuple(_ -> [zero(ring) for j in 0:N],6)
    function rhs!(n)
        square[n+1] = _product_row(W,W,n)
        cube[n+1] = _product_row(square,W,n)
        A[n+1] = (U[n+1]*Z^2 - 4*_product_row(square,U,n)+4*_product_row(H,cube,n))*K(1//3)
        B[n+1] = (4cube[n+1]-3W[n+1]*Z^2)*K(1//9)
        C[n+1] = (2*_product_row(H,square,n)-H[n+1]*Z^2-2*_product_row(W,U,n))*K(1//3)
        D[n+1] = square[n+1]*K(2//9)
    end
    get(P,n,k,j) = n<0 || abs(k)>2n+j ? zero(b) : Nemo.coeff(P[n+1],2n+j+k)
    lower(n,k) = (-n+i*k*b)*get(W,n,k,1)
    function force(n,k)
        # Right side of (1−k²) Wₙ, after eliminating Uₙ.
        return get(A,n-1,k,3)+get(B,n-2,k,3)-
            i*k*lower(n-1,k)-(-n+1+i*k*b)*get(U,n-1,k,1)
    end
    hforce(n,k) = get(C,n-1,k,2)+get(D,n-2,k,2)-(-n+1+i*k*b)*get(H,n-1,k,0)
    rhs!(0)
    for n in 1:N
        w,u,h = zero(ring),zero(ring),zero(ring)
        for k in -2n-1:2:2n+1
            q = abs(k)==1 ? zero(b) : force(n,k)/(1-k^2)
            Nemo.setcoeff!(w,k+2n+1,q)
            Nemo.setcoeff!(u,k+2n+1,i*k*q+lower(n-1,k))
        end
        for k in -2n:2:2n
            k==0 && continue
            Nemo.setcoeff!(h,k+2n,hforce(n,k)/(i*k))
        end
        push!(W,w); push!(U,u); push!(H,h)
        rhs!(n)
        p,q = -force(n+1,1),-force(n+1,-1)
        sine,cosine,avg = i*(p-q),p+q,-hforce(n+1,0)
        a = 3cosine/(6n-2)
        f = (avg+4b*a/3)/n
        d = (f-sine-4b*a)/(2n)
        for k in (-1,1)
            y = (d-i*k*a)/2
            Nemo.setcoeff!(w,k+2n+1,y)
            Nemo.setcoeff!(u,k+2n+1,i*k*y+lower(n-1,k))
        end
        Nemo.setcoeff!(h,2n,f)
        rhs!(n)
    end
    return W,U,H
end

function _pole_eval(P,j,T,φ; correction=false)
    K = parent(φ)
    i = K(im)
    N = length(P)-1
    v = zero(φ)
    norms = [zero(T) for n in 0:N]
    for n in 0:N, k in -2n-j:2:2n+j
        a = Nemo.coeff(P[n+1],k+2n+j)/T^n
        norms[n+1] += abs(a)
        if !correction || n>0
            v += a*exp(i*k*φ)
        end
    end
    return real(v),norms
end

function _pole_bound(W,U,H,T,b)
    N = length(W)-1
    R = parent(T)
    ring,Z = Nemo.polynomial_ring(R,"Z";cached=false)
    w,u,h = ring(W),ring(U),ring(H)
    # Store coefficients already divided by T^n. Multiply the residual
    # by T, so the first discarded power is Z^N after a shift down.
    major = ((1+4w^2)*u+4h*w^3+(2w^2+1)*h+2w*u)*(R(1)/3) +
            Z*(4w^3+3w+2w^2)*inv(9T)
    tail = sum(Nemo.coeff(major,n) for n in N:4N)
    B = (tail+(N+(2N+1)*abs(b))*(W[end]+U[end]+H[end]))/N
    p,q,r = sum(W)+2B,sum(U)+2B,sum(H)+2B
    lip = (8p*q+12r*p^2+1+4p^2+4p^3+4p*r+2q+2p+2p^2+1)/3 +
          (12p^2+3+4p)/(9T)
    2lip < N || throw(DomainError(T,"Increase order or distance from the origin"))
    return 2B
end

"""
    pii_pole_ray(z, b, phase; order=48, bits=256)

Read the reciprocal 1/q and its z derivative for the real pole-bearing
PII(0) family at negative z. The chart encloses the poles as zeros of
the reciprocal. Phase convention as in `pii_pole_parameters`.
"""
function pii_pole_ray(z,b,phase;order=48,bits=256)
    R,K = Nemo.ArbField(bits),Nemo.AcbField(bits)
    x = -R(z)
    x > 0 && order > 0 || throw(DomainError((z,order),"Need z < 0 and positive order"))
    t = 2x*sqrt(x)/3
    φ = K(t+R(b)*log(12t)+R(phase))
    w,u,h = _pole_rows(K(R(b)),order)
    W,A = _pole_eval(w,1,t,φ)
    U,B = _pole_eval(u,1,t,φ)
    _,C = _pole_eval(h,0,t,φ)
    e = _pole_bound(A,B,C,t,R(b))
    r = Nemo.ball(W,e)
    return (; reciprocal=r/sqrt(x),derivative=r/(3t)-Nemo.ball(U,e))
end

export pii_pole_stokes

function _pole_corrections(K,t,b,ψ,N)
    w,u,h = _pole_rows(K(b),N)
    W,A = _pole_eval(w,1,t,K(ψ);correction=true)
    U,B = _pole_eval(u,1,t,K(ψ);correction=true)
    H,C = _pole_eval(h,0,t,K(ψ);correction=true)
    e = _pole_bound(A,B,C,t,b)
    return Nemo.ball(W,e),Nemo.ball(U,e),Nemo.ball(H,e)
end

"""
    pii_pole_stokes(z, (q,v); bits=256, error=0, order=32, iterations=12)
    pii_pole_stokes(germ; ...)

Recover the three PII(0) Stokes multipliers locally on the negative
pole-bearing ray, without a return integration. Use a real ordinary
point away from a turning point of the reciprocal. The inclusion and
root tests in pole_ray.md must succeed. With an atlas the bounds are
conditional on its state errors.
"""
function pii_pole_stokes(z,(q,v);bits=256,error=0,order=32,iterations=12)
    R,K = Nemo.ArbField(bits),Nemo.AcbField(bits)
    isreal(z) || throw(DomainError(z,"Need real z"))
    x = -R(real(z))
    x > 0 && order > 0 && iterations > 0 || throw(DomainError(z,"Use negative z and positive orders"))
    ε,δ = error isa Number ? (error,error) : error
    abs(imag(q)) <= ε && abs(imag(v)) <= δ ||
        throw(DomainError((q,v),"The germ must enclose real data"))
    u,p = Nemo.ball(R(real(q)),R(ε)),Nemo.ball(R(real(v)),R(δ))
    t = 2x*sqrt(x)/3
    r = inv(u)
    W = sqrt(x)*r
    H = (p^2-u^4+x*u^2+p*r)/sqrt(x)
    slope = p*r^2
    sign_test = slope+r^3/2
    abs(W)<1 && !Nemo.contains_zero(sign_test) ||
        throw(DomainError(z,"Choose a point away from a turning point"))
    π₀ = Nemo.const_pi(R)
    angle_of(y) = slope+W/(3t)>0 ? asin(y) : π₀-asin(y)
    b = Nemo.ball(-H/2,4*(1+abs(H))^2/t)
    ψ = Nemo.ball(angle_of(W),4*(1+abs(H))^2/t)
    for j in 1:iterations
        w,u1,h = _pole_corrections(K,t,b,ψ,order)
        b1,ψ1 = (h-H)/2,angle_of(W-w)
        if j==1
            Nemo.contains(b,b1) && Nemo.contains(ψ,ψ1) &&
                sign_test*(cos(ψ)+u1-W/(3t)+r^3/2)>0 ||
                throw(DomainError(z,"No self-map on the pole chart. Choose a more distant point"))
        end
        b,ψ = b1,ψ1
    end
    phase = ψ-t-b*log(12t)
    a = phase+imag(Nemo.lgamma(K(1//2)+K(im)*b))
    s = K(im)*sqrt(1+exp(2π₀*b))*exp(-K(im)*a)
    isfinite(s) || throw(DomainError(z,"Unresolved far-ray inverse"))
    return (-conj(s),s,(s-conj(s))/exp(2π₀*b))
end

function pii_pole_stokes(g::Germ;kwargs...)
    e = g.error isa AbstractMatrix ? Tuple(sum(abs,row) for row in eachrow(g.error)) : g.error
    return pii_pole_stokes(g.z,g.state;error=e,kwargs...)
end

export pii_pole_boxes, PIIPoleBand

# One angular exponential per trial point. The harmonics of row j
# have the storage shift 2j+1, hence the Horner variable z⁻²/t.
function _pole_horner(rows,z,y)
    v = zero(z)
    for p in Iterators.reverse(rows)
        v = y*v+Nemo.evaluate(p,z)
    end
    return real(v/z)
end

"""
    PIIPoleBand(b, phase; start=320, order=40, bits=256)

Precompute the Fourier coefficients and prove a single tail bound
for an entire pole-bearing half-ray of real PII(0). Reuse it in
`pii_pole_ray(z,band)` and `pii_pole_boxes(indices,band)`.
"""
struct PIIPoleBand{P}
    T::Nemo.ArbFieldElem
    β::Nemo.ArbFieldElem
    θ::Nemo.ArbFieldElem
    e::Nemo.ArbFieldElem
    order::Int
    w::P
    u::P
end
function PIIPoleBand(b,phase;start=320,order=40,bits=256)
    R,K = Nemo.ArbField(bits),Nemo.AcbField(bits)
    T,p,β,θ = R(start),Nemo.const_pi(R),R(b),R(phase)
    T>abs(β) && order>0 || throw(DomainError((start,order)))
    w,u,h = _pole_rows(K(β),order)
    A,B,C = map((w,u,h),(1,1,0)) do P,j
        last(_pole_eval(P,j,T,K(0)))
    end
    e = _pole_bound(A,B,C,T,β)
    max(sum(A[2:end]),sum(B[2:end]))+e < R(1//4) ||
        throw(DomainError(start,"No uniform phase separation"))
    return PIIPoleBand(T,β,θ,e,Int(order),w,u)
end
function _pole_trial(B::PIIPoleBand,t)
    K = Nemo.base_ring(parent(first(B.w)))
    z = exp(K(im)*(t+B.β*log(12t)+B.θ))
    y = inv(z^2*t)
    return _pole_horner(B.w,z,y),_pole_horner(B.u,z,y)
end
function pii_pole_ray(z,B::PIIPoleBand)
    x = -parent(B.T)(z)
    x>0 || throw(DomainError(z,"Need a negative argument"))
    t = 2x*sqrt(x)/3
    t>B.T || throw(DomainError(z,"Outside the proved half-ray"))
    w,u = _pole_trial(B,t)
    e = B.e*(B.T/t)^B.order
    r = Nemo.ball(w,e)
    return (;reciprocal=r/sqrt(x),derivative=r/(3t)-Nemo.ball(u,e))
end

"""
    pii_pole_boxes(indices, b, phase; start=320, order=40, bits=256)

Enclose the unique real pole in each requested phase cell of the
PII(0) real pole-bearing chart. Cell n is centered at
t+b log(12t)+phase = nπ, t=2(−z)^(3/2)/3. The lower bound `start`
is in t. Consecutive indices give consecutive poles, with the
residues proved by the same uniform test. See pole_ray.md.
"""
function pii_pole_boxes(indices,b,phase;start=320,order=40,bits=256)
    return pii_pole_boxes(indices,PIIPoleBand(b,phase;start,order,bits))
end
function pii_pole_boxes(indices,B::PIIPoleBand)
    (;T,β,θ,e,order) = B
    p = Nemo.const_pi(parent(T))
    φ(t) = t+β*log(12t)+θ
    trial(t) = _pole_trial(B,t)
    return map(indices) do n
        n isa Integer && φ(T)<(n-1//4)*p ||
            throw(DomainError(n,"Use an integer with the entire cell above start"))
        t = Nemo.midpoint(n*p-θ)
        t>0 || throw(DomainError(n))
        t = Nemo.midpoint(n*p-θ-β*log(12t))
        for _ in 1:5
            t>T || throw(DomainError(t,"Pole iteration left the chart"))
            a,v = trial(t)
            t = Nemo.midpoint(t-a/v)
        end
        t>T && abs(φ(t)-n*p)<p/4 || throw(DomainError(n,"Missed the requested cell"))
        a,_ = trial(t)
        root = Nemo.ball(t,3*(abs(a)+e*(T/t)^order))
        root>0 || throw(DomainError(n))
        position = -exp(2log(3root/2)/3)
        return (;index=n,position,residue=isodd(n) ? 1 : -1)
    end
end
