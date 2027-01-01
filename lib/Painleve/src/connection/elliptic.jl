# The elliptic PI end inside a sector, in the symmetric direction.
# Derivation, including the normalization of the lattice, in elliptic.md.
export pi_elliptic_parameters, pi_elliptic_state

function _boutroux_lattice(bits)
    K,R = Nemo.AcbField(bits),Nemo.ArbField(bits)
    π₁ = Nemo.const_pi(R)
    # q is the signed Eisenstein nome. The real action is zero
    # precisely when the derivative of E4 vanishes.
    n = cld(bits,3)+8
    ring,_ = Nemo.polynomial_ring(R,"q";cached=false)
    function eisenstein(k,s)
        a = zeros(BigInt,n+1)
        a[1] = 1
        for d in 1:n
            v = s*big(d)^k
            for j in d:d:n
                a[j+1] += v
            end
        end
        return ring(R.(a))
    end
    f,g = eisenstein(3,240),eisenstein(5,-504)
    D = Nemo.derivative(f)
    DD = Nemo.derivative(D)
    q = R(-77//1000)
    for _ in 1:ceil(Int,log2(bits))+1
        q = Nemo.midpoint(q-Nemo.evaluate(D,q)/Nemo.evaluate(DD,q))
    end
    δ = R(2)^(-bits+12)
    tail = 1024*R(n+1)^6*R(10)^(-n)
    a,b = q-δ,q+δ
    -R(1//10)<a<b<0 && Nemo.evaluate(D,a)<-tail && Nemo.evaluate(D,b)>tail ||
        throw(DomainError(q,"Failed to bracket the Boutroux root"))
    Q = Nemo.ball(q,δ)
    E4,E6 = map(p->Nemo.ball(Nemo.evaluate(p,Q),tail),(f,g))
    Ω = sqrt(sqrt(-2π₁^4*E4/3))
    A = -8π₁^6*E6/(27Ω^6)
    H = -Ω*log(-Q)/π₁
    τ = K(1//2)+K(im)*H/(2Ω)
    return (;nome=Q,Ω,H,τ,A)
end

# Use a single analytic logarithm throughout the computation.
_ellog(z) = real(z)<0 ? log(-z)+parent(z)(im)*_pi(z) : log(z)

"""
    pi_elliptic_parameters(s; ray=0,bits=256)

Elliptic PI connection in the middle of any of the five sectors.
The rotated solution is ω²u(ωx), ω=exp(2πi ray/5). Its leading
term divided by √x is ℘(t−shift;−2,−A), t=4x^(5/4)/5. The second
constant `offset` fixes the first correction to the Hamiltonian.
"""
function pi_elliptic_parameters(s;ray::Integer=0,bits=256)
    L = _boutroux_lattice(bits)
    K = parent(L.τ)
    i,π₁ = K(im),_pi(L.τ)
    s1,s4 = (K(s[mod1(j-2ray,5)]) for j in (2,5))
    Nemo.contains_zero(s1*s4) && throw(DomainError(s,"The elliptic branch needs two nonzero shears"))
    a,b = -i*L.H,(L.Ω-i*L.H)/2
    l = _ellog(s4/s1)
    shift = (a*_ellog(i*s1)+b*l)/(2π₁*i)
    offset = -8l/(5a)+32π₁*i*shift/(5L.Ω*a)
    return (;L...,shift,offset,ray=mod(ray,5))
end

function _elliptic_point(L,s)
    u = s/L.Ω
    return Nemo.weierstrass_p(u,L.τ)/L.Ω^2,Nemo.weierstrass_p_prime(u,L.τ)/L.Ω^3
end

function _theta_derivative(L,s)
    K = parent(L.τ)
    π₁ = _pi(L.τ)
    u = s/L.Ω
    # Reduce the logarithmic derivative of theta_1 by quasi-periodicity.
    j = round(BigInt,BigFloat(imag(u)/imag(L.τ)))
    u -= j*L.τ
    z = exp(2π₁*K(im)*u)
    q = L.nome
    r = abs(q)*exp(2π₁*abs(imag(u)))
    r<1 || throw(DomainError(u,"No convergent theta majorant"))
    h = cospi(u)/sinpi(u)-2j*K(im)
    v,w,Q = one(z),one(z),one(q)
    n = ceil(Int,precision(K)*log(2)/(-log(Float64(r,RoundUp))))+1
    for _ in 1:n
        v *= z
        w /= z
        Q *= q
        h -= 2K(im)*(v-w)*Q/(1-Q)
    end
    e = 4r^(n+1)/((1-abs(q))*(1-r))
    return π₁*_widen(h,e)/L.Ω
end
_elliptic_beta(L,s) = L.offset+8*_theta_derivative(L,s)/5

function _reduce_real(L,s)
    return s-round(BigInt,BigFloat(real(s)/L.Ω))*L.Ω
end

# Cover one real period in the s-plane with tubes around the centres
# of the mesh. Use p″=6p²+1 and β′=−(8p+6A)/5 for the variation.
function _elliptic_tube(L,y,tiles,width)
    K,R = parent(L.τ),parent(L.Ω)
    ρ = R(width)
    d = ρ+L.Ω/(2tiles)
    upper(a) = BigFloat(a,RoundUp)
    lower(a) = BigFloat(a,RoundDown)
    pmax,wmax,amax,wmin = zero(BigFloat),zero(BigFloat),zero(BigFloat),BigFloat(Inf)
    for k in 1:tiles
        s = K((2k-1)//(2tiles))*L.Ω+K(im)*y
        p,w = _elliptic_point(L,s)
        a = 6*(abs(p)+1)^2+1
        W = abs(w)+a*d
        W*d<1 || throw(DomainError(y,"Reduce the tube width or refine the period mesh"))
        pmax = max(pmax,upper(abs(p)+d*W))
        wmax = max(wmax,upper(W))
        wmin = min(wmin,lower(abs(w)-d*a))
        amax = max(amax,upper(a))
    end
    wmin>0 || throw(DomainError(y,"Move the horizontal line away from the elliptic turning points"))
    P,W,M,m = R.((pmax,wmax,amax,wmin))
    C = (8P+6abs(L.A))/5
    B = abs(_elliptic_beta(L,K(im)*y))+C*(L.Ω/2+ρ)+1
    return (;ρ,P,W,M,m,C,B)
end

function _elliptic_bounds(L,U,T)
    (;ρ,P,W,M,m,C,B) = U
    T>0 && B/(m^2*T)<1//2 || throw(DomainError(T,"Increase the Boutroux time"))
    f1 = inv(2m^2)
    f = B*f1+2P/(5m)
    g = B/5+C*f
    g1 = 1//5+C*f1
    r = B^2/(2m^4)
    H = f+r/T
    J = g+C*r/T
    Dh = (2L.Ω*f+f*H+L.Ω*f1*J+r)/T
    Db = (2L.Ω*g+g*H+L.Ω*g1*J+C*r)/T
    Dh<ρ && Db<1 || throw(DomainError(T,"The periodic primitive bound did not close"))
    return Dh,Db
end

"""
    pi_elliptic_state(t,L;tiles=512,width=1//256)

Enclosed PI state at z=ω(5t/4)^(4/5), from `L=pi_elliptic_parameters(s)`.
The time t can be complex. Requires a horizontal line clear of poles
and half periods and sufficiently large Re t. Returns the physical
state, scaled value and slope, the Hamiltonian correction and bounds
for both asymptotic coordinates. See elliptic.md.
"""
function pi_elliptic_state(t,L;tiles::Integer=512,width=1//256)
    tiles>0 && width>0 || throw(DomainError((tiles,width)))
    K = parent(L.τ)
    t = K(t)
    s = _reduce_real(L,t-L.shift)
    U = _elliptic_tube(L,imag(s),tiles,width)
    Dh,Db = _elliptic_bounds(L,U,real(t))
    p,w = _elliptic_point(L,s)
    scaled = _widen(p,U.W*Dh)
    wp = _widen(w,U.M*Dh)
    b = _widen(_elliptic_beta(L,s),U.C*Dh+Db)
    slope = wp*sqrt(1+b/(t*wp^2))
    ω = exp(2K(im)*_pi(t)*L.ray/5)
    x = exp(4log(5t/4)/5)
    value = sqrt(x)*scaled/ω^2
    derivative = exp(3log(x)/4)*slope/ω^3
    all(isfinite,(value,derivative)) || throw(DomainError(t,"Unresolved elliptic read"))
    return (;z=ω*x,value,derivative,scaled,slope,correction=b,phase_error=Dh,correction_error=Db)
end

export pi_elliptic_pole

"""
    pi_elliptic_pole(L,n; row=0,tiles=512)

Prove and enclose a double pole in the nth cell of an interior
elliptic PI string. The cell centre in Boutroux time is
`L.shift + n*L.Ω + row*(-L.Ω+im*L.H)/2`. The unique zero proof
holds in a disc of radius 1/2 there. Cell indices are lattice
labels, without a claim about the poles in a bounded region.
"""
function pi_elliptic_pole(L,n::Integer;row::Integer=0,tiles=512)
    K,R = parent(L.τ),parent(L.Ω)
    i = K(im)
    t = L.shift+K(n)*L.Ω+K(row)*(i*L.H-L.Ω)/2
    T = real(t)-R(1//2)
    T>100 && abs(L.A)<R(3//5) || throw(DomainError(n,"Use a more distant cell"))
    h = i*L.H/8
    a = pi_elliptic_state(t+h,L;tiles)
    q = i/sqrt(-a.scaled)
    p,_ = _elliptic_point(L,h)
    err = _elliptic_pole_error(one(K),a,h,T,q,i/sqrt(-p),n)
    time = _widen(t,err)
    ω = exp(2i*_pi(t)*L.ray/5)
    position = ω*exp(4log(5time/4)/5)
    return (;position,time,index=n,row,multiplicity=2,shift_error=err)
end

export pi_elliptic_read

"""
    pi_elliptic_read(t,L; steps=64,tiles=512,width=1//256)

Enclose the PI elliptic state also on a row of poles or turning
points. Use a short vertical path from a regular horizontal line.
This permits real reads of real data. The segment must avoid poles,
and the error test must close. Use `pi_elliptic_pole` at a pole.
"""
function pi_elliptic_read(t,L;steps::Integer=64,tiles::Integer=512,width=1//256)
    steps>0 || throw(DomainError(steps))
    K,R = parent(L.τ),parent(L.Ω)
    t = K(t)
    T = real(t)
    s = _reduce_real(L,t-L.shift)
    j = round(BigInt,BigFloat(4imag(s)/L.H-1//2))
    h = K(im)*((2j+1)*L.H/8-imag(s))
    a = pi_elliptic_state(t+h,L;tiles,width)
    d = abs(h)
    δ = d/(2steps)
    P,W = zero(BigFloat),zero(BigFloat)
    for k in 1:steps
        p,w = _elliptic_point(L,s+h*((2k-1)//(2steps)))
        V = abs(w)+δ*(6*(abs(p)+1)^2+1)
        V*δ<1 || throw(DomainError(t,"Refine the vertical mesh or move away from the pole"))
        P = max(P,BigFloat(abs(p)+δ*V,RoundUp))
        W = max(W,BigFloat(V,RoundUp))
    end
    P,W = R(P),R(W)
    p₀,w₀ = _elliptic_point(L,s+h)
    β₀ = _elliptic_beta(L,s+h)
    κ = sqrt(12P+1)
    E₀ = abs(a.scaled-p₀)+abs(a.slope-w₀)/κ
    U = (E₀+d*(2P+3W/κ)/(5T))*exp((κ+1/T)*d)
    6U<1 || throw(DomainError(t,"Vertical error bound too large"))
    B = abs(β₀)+d*(8P+6abs(L.A))/5
    D = (abs(a.correction-β₀)+d*(8U+B/T)/5)*exp(d/(5T))
    p,w = _elliptic_point(L,s)
    scaled,slope = _widen(p,U),_widen(w,κ*U)
    correction = _widen(_elliptic_beta(L,s),D)
    ω = exp(2K(im)*_pi(t)*L.ray/5)
    x = exp(4log(5t/4)/5)
    value = sqrt(x)*scaled/ω^2
    derivative = exp(3log(x)/4)*slope/ω^3
    all(isfinite,(value,derivative,correction)) || throw(DomainError(t,"Unresolved vertical read"))
    return (;z=ω*x,value,derivative,scaled,slope,correction,value_error=U,correction_error=D)
end

function _elliptic_pole_error(λ,a,h,T,q,q0,n)
    R = parent(T)
    abs(h)<1//2 && abs(q-h)<1//40 && abs(q)>1//4 ||
        throw(DomainError(n,"Unresolved inverse square root"))
    g = a.correction-8λ/(5q)
    G = abs(g)+2
    G/T<1//10 || throw(DomainError(n,"Increase the cell index"))
    # Select the regular branch of −q³w/2 at the entrance.
    real(-q^3*a.slope)>0 || throw(DomainError(n,"Wrong sign at the initial point"))
    diff = abs(q-q0)
    # On the disc |q|<3/5 and |g|≤G. A uniform Gronwall
    # estimate relative to the limiting inverse square root.
    err = exp(R(1//2))*(diff+(1+G/100)/T)*R(20//19)
    err<1//2 || throw(DomainError(n,"Failed pole contraction"))
    return err
end
