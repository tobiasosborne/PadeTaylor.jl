# The generic elliptic end of PII. See pii_elliptic.md.
export pii_boutroux

struct _ReflectedJacobi{L}
    canonical::L
end

function _jacobi_actions(λ,m)
    K = parent(m)
    i = K(im)
    k,e = Nemo.elliptic_k(m),Nemo.elliptic_e(m)
    kp = Nemo.elliptic_k(1-m)
    γ = i*sqrt(λ)/sqrt(1+m)
    a,b = 2k/γ,2i*kp/γ
    A = m*λ^2/(1+m)^2
    J = 2λ^2*((m-1)*k+(1+m)*e)/(3γ*(1+m)^2)
    Jb = (J*b+2i*_pi(m)*λ/3)/a
    d = λ^2*(1-m)/(2*(1+m)^3)
    return (;A,a,b,γ,J,Jb,d)
end

function _jacobi_lattice(λ)
    K = parent(λ)
    R = parent(real(λ))
    m = K(1//4,-1//4)
    for _ in 1:15
        L = _jacobi_actions(λ,m)
        l₁,l₂ = _action_inverse(L.a*L.d,L.b*L.d)
        m = _mid(m-l₁*real(L.J)-l₂*real(L.Jb))
    end
    L = _jacobi_actions(λ,m)
    l₁,l₂ = _action_inverse(L.a*L.d,L.b*L.d)
    δ = R(2)^(-precision(K)+25)
    M = _jacobi_actions(λ,_widen(m,δ))
    C = abs(l₁)*abs(M.a*M.d-L.a*L.d)+abs(l₂)*abs(M.b*M.d-L.b*L.d)
    E = abs(l₁*real(L.J)+l₂*real(L.Jb))
    C<1 && E<(1-C)*δ || throw(DomainError(λ,"No certified Jacobi modulus"))
    m = _widen(m,E/(1-C))
    L = _jacobi_actions(λ,m)
    imag(m)<0 && real(1+m)>0 && imag(L.b/L.a)>0 &&
        Nemo.contains_zero(real(L.J)) && Nemo.contains_zero(real(L.Jb)) ||
        throw(DomainError(λ,"Wrong branch of the elliptic modulus"))
    return (;m,L...)
end

"""
    pii_boutroux(e::Equation{2},s,φ; ray=0,bits=256)
    pii_boutroux(s,φ; ray=0,bits=256)

Elliptic connection parameters of PII (default α=0) for 2π/3 < |φ| < π,
relative to the rotation ω=exp(2πi ray/3). The rotated solution is
ω y(ωx). Requires nonzero s₃ and 1−s₁s₃ in the σ₂ gauge of
Its and Kapaev. The input is in the gauge of `stokes`. For φ<0 the
result wraps the reflected parameters in its field `canonical`.
"""
pii_boutroux(s,φ;kwargs...) = pii_boutroux(PII(0),s,φ;kwargs...)
function pii_boutroux(e::Equation{2},s,φ;ray::Integer=0,bits=256)
    K,R = Nemo.AcbField(bits),Nemo.ArbField(bits)
    i,π₁ = K(im),Nemo.const_pi(R)
    α = K(only(parameters(e)))
    φ = R(φ)
    if φ<0
        r = (-conj(s[2]),-conj(s[1]),-conj(s[3]))
        return _ReflectedJacobi(pii_boutroux(PII(conj(only(parameters(e)))),r,-φ;ray=-ray,bits))
    end
    2π₁/3<φ<π₁ || throw(DomainError(φ,"Use an interior direction"))
    λ = exp(i*φ)
    L = _jacobi_lattice(λ)
    s1,s3 = (-i*K(s[mod1(j-2ray,3)]) for j in (2,1))
    H = 1-s1*s3
    Nemo.contains_zero(s3*H) && throw(DomainError(s,"Degenerate connection data"))
    l,h = _ellog(s3),_ellog(H)
    shift = (-2L.a*l-L.b*h)/(2π₁*i)+L.b/2
    offset = (4L.J*l+2L.Jb*h)/(2π₁*i)-L.Jb
    τ = L.b/L.a
    nome = exp(2π₁*i*τ)
    return (;L...,λ,φ,α,shift,offset,nome,τ,Ω=L.a,c=L.b,ray=mod(ray,3))
end

function _jacobi_point(L,s,n)
    K = parent(L.Ω)
    _,c₂,c₃,c₄ = Nemo.jacobi_theta(zero(K),L.τ)
    t₁,t₂,t₃,t₄ = Nemo.jacobi_theta(s/L.a+L.τ/2,L.τ)
    p = -L.γ*sqrt(L.m)*c₃*t₁/(c₂*t₄)
    r = -L.γ^2*sqrt(L.m)*c₄^2*t₂*t₃/(c₂*c₃*t₄^2)
    return isodd(n) ? (-p,-r) : (p,r)
end
function _jacobi_beta(L,s,n,m)
    return L.offset+2L.λ*_theta_derivative(L,s)/3-2L.J*s/L.a-2(n*L.J+m*L.Jb)
end

function _jacobi_bounds(L,t,s)
    R = parent(real(L.Ω))
    A,T = abs(L.A),real(t)
    T>100 && A<13//50 || throw(DomainError(t,"Unresolved time or lattice"))
    h = _elliptic_clearance(L,s,11//25;zero_regular=true)
    d = R(2//5)
    κ = 2*_pi(L.λ)/(3abs(L.Ω)*h)
    B = 1+abs(L.offset)+2/(3d)+(4A/3+2//9)*d+2d/3*(1/(2d^2)+1//3)+
        2κ*(d+abs(imag(t-conj(L.λ)*L.shift))+R(26//25))
    V = 3/(8A*abs(L.λ^2-4L.A))
    pmax,pmin = inv(17d/20),inv(23d/20)
    function norms(p,m)
        C = (2p^2+4A)/3
        U = V*(4p^3+4abs(L.λ^2-2L.A)*p)/3
        extra = 4abs(L.α)*p/3
        Z = (1+extra/B)/m^2
        f = B*Z/2+p/(3m)
        g = B/3+C*f
        Q = U*B/m+V*B^2+4V*p^2/9
        Q += 2abs(L.α)*(2p^2+1)/(3abs(L.λ^2-4L.A)*m)
        return (C,Z,f,g,Q,U/m+2V*B,(1+extra/B)*p/(3m))
    end
    M = norms(pmax,17pmin^2/20)
    maxbound(x,y) = R(max(BigFloat(x,RoundUp),BigFloat(y,RoundUp)))
    for E in (-L.λ/(1+L.m),-L.λ*L.m/(1+L.m))
        D = abs(2*E+L.λ)
        abs(E)<pmin^2 && D>0 || throw(DomainError(E,"Unresolved turning point"))
        p = sqrt(abs(E)+abs(E)*D/(pmin^2-abs(E)))
        m = sqrt(abs(E))*D*pmin/(pmax^2+abs(E))
        M = map(maxbound,M,norms(p,m))
    end
    return _primitive_bounds(M,B,T)
end

export pii_boutroux_state
"""
    pii_boutroux_state(t,L)

Enclose (y,y′) from `L=pii_boutroux(s,φ)` at
x=ω exp(iφ)(3t/2)^(2/3). Use a large t in a horizontal strip,
at elliptic distance above 0.44 from every pole and turning point.
The scaled state and Hamiltonian correction have separate enclosures.
"""
function pii_boutroux_state(t,L)
    K = parent(L.Ω)
    t = K(t)
    s,n,m = _boutroux_cell(L,t)
    (;Dh,Db,C) = _jacobi_bounds(L,t,s)
    p,w = _jacobi_point(L,_mid(s),n)
    δ = Dh+abs(s-_mid(s))
    M = 2*(abs(p)+1)^3+abs(p)+1
    W = abs(w)+δ*M
    δ*W<1 || throw(DomainError(t,"Local elliptic enclosure is too wide"))
    scaled,r = _widen(p,δ*W),_widen(w,δ*M)
    correction = _widen(_jacobi_beta(L,s,n,m),Db+C*Dh)
    slope = r*sqrt(1+(correction+4L.α*L.λ*scaled/3)/(L.λ*t*r^2))
    ω = exp(2K(im)*_pi(t)*L.ray/3)
    x = exp(log(3t/2)/3)
    value = x*scaled/ω
    derivative = x^2*slope/ω^2
    all(isfinite,(value,derivative)) || throw(DomainError(t,"Unresolved elliptic read"))
    return (;z=ω*L.λ*x^2,value,derivative,scaled,slope,correction,phase_error=Dh,correction_error=Db)
end

export pii_boutroux_pole
"""
    pii_boutroux_pole(L,n,m)
    pii_boutroux_pole(L,t)

Prove one simple pole and its residue in the disc of radius 0.45
about (shift+n a+m b)/λ in time. The second form selects a cell
near t. Indices label the asymptotic lattice.
"""
function pii_boutroux_pole(L,n::Integer,m::Integer)
    K,R = parent(L.Ω),parent(real(L.Ω))
    t = conj(L.λ)*(L.shift+n*L.a+m*L.b)
    T = real(t)-1//2
    T>100*(1+2abs(L.α)) && abs(L.A)<13//50 || throw(DomainError(n,"Use a more distant cell"))
    h = K(89//200)
    a = pii_boutroux_state(t+conj(L.λ)*h,L)
    p,_ = _jacobi_point(L,h,n)
    q,q₀ = inv(a.scaled),inv(p)
    σ = isodd(n) ? 1 : -1
    real(-σ*q^2*a.slope)>0 || throw(DomainError(n,"Unresolved entrance sign"))
    G = abs(a.correction-2L.λ*σ/(3q))+2
    G/T<1//10 || throw(DomainError(n,"Unresolved regular coordinate"))
    err = exp(R(4//5))*(abs(q-q₀)+(1+abs(L.α)+G/16)/T)
    err<1//100 || throw(DomainError(n,"Failed pole tube test"))
    time = _widen(t,5*err/4)
    ω = exp(2K(im)*_pi(t)*L.ray/3)
    position = ω*L.λ*exp(2log(3time/2)/3)
    return (;position,time,n,m,multiplicity=1,residue=σ,shift_error=5*err/4)
end
function pii_boutroux_pole(L,t)
    _,n,m = _boutroux_cell(L,parent(L.Ω)(t))
    return pii_boutroux_pole(L,n,m)
end

function pii_boutroux_state(t,L::_ReflectedJacobi)
    y = pii_boutroux_state(conj(t),L.canonical)
    return (;y...,z=conj(y.z),value=conj(y.value),derivative=conj(y.derivative),
        scaled=conj(y.scaled),slope=conj(y.slope),correction=conj(y.correction))
end
_reflect_pole(p) = (;p...,time=conj(p.time),position=conj(p.position))
pii_boutroux_pole(L::_ReflectedJacobi,t) = _reflect_pole(pii_boutroux_pole(L.canonical,conj(t)))
pii_boutroux_pole(L::_ReflectedJacobi,n::Integer,m::Integer) =
    _reflect_pole(pii_boutroux_pole(L.canonical,n,m))

export pii_boutroux_stokes, pii_boutroux_germ

"""
    pii_boutroux_stokes(L; shift=L.shift,offset=L.offset)

Recover the three PII Stokes multipliers from both
elliptic constants and their marked lattice. For reflected sectors
the two optional inputs are in the canonical (reflected) frame.
"""
function pii_boutroux_stokes(L;shift=L.shift,offset=L.offset)
    K = parent(L.τ)
    i = K(im)
    z,B = K(shift)-L.b/2,K(offset)+L.Jb
    l = -3*(2L.Jb*z+L.b*B)/(4L.λ)
    h = 3*(L.a*B+2L.J*z)/(2L.λ)
    s₃,H = exp(l),exp(h)
    s₁ = (1-H)/s₃
    s = (i*s₃,i*s₁,-i*(s₃+s₁-2sinpi(L.α))/H)
    all(isfinite,s) || throw(DomainError(z,"Unresolved PII monodromy"))
    return ntuple(j->s[mod1(j+2L.ray,3)],3)
end
function pii_boutroux_stokes(L::_ReflectedJacobi;kwargs...)
    s = pii_boutroux_stokes(L.canonical;kwargs...)
    return (-conj(s[2]),-conj(s[1]),-conj(s[3]))
end

"""
    pii_boutroux_germ(z,L)

Enclose the physical PII germ at the BigFloat point z by mapping
that point into the elliptic chart of the selected sector.
"""
function pii_boutroux_germ(z,L)
    x = Complex{BigFloat}(z)
    K = parent(L.τ)
    ω = exp(2K(im)*_pi(L.τ)*L.ray/3)
    v = K(x)/(ω*L.λ)
    real(v)>0 || throw(DomainError(z,"Use a point on the selected ray"))
    t = 2v*sqrt(v)/3
    return _enclosed_germ(x,pii_boutroux_state(t,L))
end
function pii_boutroux_germ(z,L::_ReflectedJacobi)
    g = pii_boutroux_germ(conj(z),L.canonical)
    return Germ(conj(g.z),conj.(g.state);error=g.error)
end
