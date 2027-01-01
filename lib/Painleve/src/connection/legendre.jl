# The Legendre elliptic curve common to the V and complete III ends.
function _legendre_actions(A)
    K = parent(A)
    i = K(im)
    k = Nemo.elliptic_k(A)
    a,b = 4k,2i*Nemo.elliptic_k(1-A)
    Ea = 4*(Nemo.elliptic_e(A)-(1-A)*k)
    Eb = (Ea*b-4i*_pi(A))/a
    return (;A,a,b,Ea,Eb)
end

function _legendre_lattice(φ,bits)
    R,K = Nemo.ArbField(bits),Nemo.AcbField(bits)
    φ = R(φ)
    0<abs(φ)<Nemo.const_pi(R)/2 || throw(DomainError(φ,"Use 0 < |φ| < π/2"))
    λ = exp(K(im)*φ)
    A = K(1//2,φ>0 ? 1//2 : -1//2)
    for _ in 1:15
        L = _legendre_actions(A)
        u,v = _action_inverse(λ*L.a/2,λ*L.b/2)
        A = _mid(A-u*real(λ*L.Ea)-v*real(λ*L.Eb))
    end
    L = _legendre_actions(A)
    u,v = _action_inverse(λ*L.a/2,λ*L.b/2)
    δ = R(2)^(-bits+24)
    M = _legendre_actions(_widen(A,δ))
    C = (abs(u)*abs(M.a-L.a)+abs(v)*abs(M.b-L.b))/2
    E = abs(u*real(λ*L.Ea)+v*real(λ*L.Eb))
    C<1 && E<(1-C)*δ || throw(DomainError(φ,"Unresolved Legendre modulus"))
    L = _legendre_actions(_widen(A,E/(1-C)))
    0<real(L.A)<1 && φ*imag(L.A)>0 && imag(L.b/L.a)>0 ||
        throw(DomainError(φ,"Wrong branch of the Legendre modulus"))
    τ = 2L.b/L.a
    return (;L...,λ,Ω=L.a,c=2L.b,τ,nome=exp(2K(im)*_pi(A)*τ))
end

function _legendre_point(L,s,n)
    K = parent(s)
    _,c₂,c₃,c₄ = Nemo.jacobi_theta(zero(K),L.τ)
    t₁,t₂,t₃,t₄ = Nemo.jacobi_theta(s/L.a+L.τ/2,L.τ)
    p = sqrt(L.A)*c₃*t₁/(c₂*t₄)
    w = sqrt(L.A)*c₄^2*t₂*t₃/(2c₂*c₃*t₄^2)
    return isodd(n) ? (-p,-w) : (p,w)
end

# Signed powers on the universal cover. Both generators have determinant
# one, including when a pair of eigenvalues coalesces.
_legendre_inverse(M) = (M[4],-M[2],-M[3],M[1])

function _legendre_turn(M,j)
    l = big(j)
    l<0 && (M=_legendre_inverse(M);l=-l)
    V = _eye(M[1])
    while l>0
        isodd(l) && (V=_mul(M,V))
        l >>= 1
        l>0 && (M=_mul(M,M))
    end
    return V
end

export pv_boutroux

"""
    pv_boutroux(e::Equation{5},data,φ;ray=0,bits=256)

Connect PV monodromy at positive scaled x=√(−2δ) z to the
sector arg(x) = ray*π+φ for 0<|φ|<π/2. Supply `monodromy_data`
on this marking with nonzero finite coordinates P,h in legendre_matching.md.
The shift marks a pole of (y+1)/(y−1). Odd half-turns use the reciprocal
solution in the chart. The returned state converts back to physical y.
"""
function pv_boutroux(e::Equation{5},data,φ;ray::Integer=0,bits=256)
    L = _legendre_lattice(φ,bits)
    K = parent(L.λ)
    πi = K(im)*_pi(L.λ)
    α,β,γ,δ = K.(parameters(e))
    k = sqrt(-2δ)
    Nemo.contains_zero(k) && throw(DomainError(δ,"Need nonzero δ"))
    γ /= k
    u,v,m = K.(data.exponents)
    θ,d = -2m,2(u-v)
    S = (K(1),K(0),K(data.infinity[1]),K(1))
    M,N = map(X->_conjugate(S,K.(X)),data.loops)
    ε = isodd(ray) ? -1 : 1
    if !iszero(ray)
        # Use the total loop from the two shears, avoiding cancellation
        # of exponentially large entries on non-principal lifts.
        w = exp(-πi*θ)
        l,u = K.(data.infinity)
        W = (w,-w*u,-w*l,inv(w)+w*l*u)
        j = fld(big(ray),2)
        F = _legendre_turn(W,j)
        G = isodd(ray) ? _mul(W,F) : F
        isodd(ray) && ((M,N) = (N,M))
        M = _mul(F,_mul(M,_legendre_inverse(F)))
        N = _mul(G,_mul(N,_legendre_inverse(G)))
    end
    P = M[3]*N[2]
    h = φ<0 ? M[1] : exp(-πi*θ)/N[1]
    l = _ellog(P)+πi*θ
    x₀ = -(L.b*l+L.a*_ellog(h))/πi-L.a*θ/2
    shift = x₀+L.b
    offset = (-8l-2L.Ea*shift+8πi)/L.a
    all(isfinite,(shift,offset)) || throw(DomainError(φ,"Degenerate PV elliptic data"))
    return (;L...,shift,offset,ray,k=ε*k,γ,θ,d=ε*d,lower=φ<0,coordinates=(P,h))
end

function _pv_beta(L,s,n,m)
    return L.offset-8*_theta_derivative(L,s)-2L.Ea*s/L.a-2(n*L.Ea+2m*L.Eb)
end

export piii_boutroux

"""
    piii_boutroux(e::Equation{3},data,φ;ray=0,bits=256)

Elliptic connection of complete PIII for 0<|φ|<π/2 in the
coordinate X=8cz rotated by ray*π. Use the marking at positive cz.
The returned state converts back from the rotated solution to physical y.
Require finite nonzero P,g as defined in legendre_matching.md.
"""
function piii_boutroux(e::Equation{3},data,φ;ray::Integer=0,bits=256)
    L = _legendre_lattice(φ,bits)
    K = parent(L.λ)
    i,π₁ = K(im),_pi(L.λ)
    α,β,γ,δ = K.(parameters(e))
    p,r = sqrt(γ)/2,sqrt(-δ)/2
    k = sqrt(p*r)
    Nemo.contains_zero(k) && throw(DomainError(γ,"Need nonzero γ,δ"))
    α,β = α/p,β/r
    θ₀,θ = -β/4,1+α/4
    s,t = K.(data.infinity),K.(data.zero)
    T = _inv2(K.(data.connection))
    ε = isodd(ray) ? -1 : 1
    if !iszero(ray)
        T = _mul(_legendre_turn(_turn_from_shears(θ₀/2,t),ray),T)
    end
    l,u = (K(1),K(0),s[1],K(1)),(K(1),s[2],K(0),K(1))
    v = (K(1),K(0),-t[1],K(1))
    J = (K(0),K(1),K(1),K(0))
    G = _mul(J,_mul(v,_mul(T,l)))
    H = _mul(J,_mul(T,_mul(l,u)))
    P = G[2]*G[3]/_det2(G)
    g = φ<0 ? G[2]*H[3]/(G[4]*H[1]) : G[1]*H[4]/(G[3]*H[2])
    σ = φ>0 ? 1 : -1
    a,b = i*(σ*L.a/2-L.b),i*L.a/2
    Ja = 2i*(σ*L.Ea-2L.Eb)
    g = -exp(-π₁*i*θ₀)*g
    shift = -4i*((a*_ellog(P)+b*_ellog(g))/(2π₁*i)-a*(θ₀-θ+2)/4-b/2)
    offset = 2*(4π₁*i-4*_ellog(g)-i*shift*Ja/4)/(i*a)
    all(isfinite,(shift,offset)) || throw(DomainError(φ,"Degenerate PIII elliptic data"))
    return (;L...,shift,offset,ray,k=8ε*k,factor=ε*k/p,α,β,θ₀,θ,σ,coordinates=(P,g))
end

function _third_point(L,s,n,m)
    _,c₂,c₃,c₄ = Nemo.jacobi_theta(zero(s),L.τ)
    t₁,t₂,t₃,t₄ = Nemo.jacobi_theta(s/L.a,L.τ)
    sn,cn,dn = c₃*t₁/(c₂*t₄),c₄*t₂/(c₂*t₄),c₄*t₃/(c₃*t₄)
    p,r,χ = -1/sn,cn*dn/(2sn^2),cn/sn
    return (isodd(n) ? -p : p,isodd(n) ? -r : r,isodd(m) ? -χ : χ)
end

function _legendre_bounds(L,t,s,j,l,d,θ)
    R = parent(real(s))
    A,T = abs(L.A),real(t)
    T>100 && A<6//5 || throw(DomainError(t,"Unresolved time or lattice"))
    h = _elliptic_clearance(L,s,11//25;zero_regular=true)
    κ = 8*_pi(s)/(abs(L.a)*h)
    δ = R(2//5)
    B = 1+abs(L.offset)+8/δ+δ*(4/δ^2+2A)+
        2κ*(δ+abs(imag(t-conj(L.λ)*L.shift))+R(26//25))
    pmax,pmin = 2/(9δ/10),2/(11δ/10)
    c = 1/(2A*abs(1-L.A))
    function norms(p,m)
        χ = sqrt(p^2+1)
        C = 2(p^2+A)
        F = (B+abs(j)*p+abs(l)*χ)*(1+p^2)/(8m^2)
        U = (2abs(d*θ)*p+abs(d)^2+abs(θ)^2)/m^2
        Q = c*(p*(1+p^2)*B/m+B^2/4+4p^2)+abs(j)*(1+p^2)/(2abs(1-L.A)*m)+abs(l)*p*χ/(2A*m)
        Q₁ = c*(p*(1+p^2)/m+B/2)
        return C,F,U,Q,Q₁
    end
    M = norms(pmax,9pmin^2/20)
    larger(x,y) = R(max(BigFloat(x,RoundUp),BigFloat(y,RoundUp)))
    for e in (L.A,one(L.A))
        D = abs(1-L.A)
        p = sqrt(abs(e)+abs(e)*D/(pmin^2-abs(e)))
        m = sqrt(abs(e))*D*pmin/(2*(pmax^2+abs(e)))
        M = map(larger,M,norms(p,m))
    end
    C,F,U,Q,Q₁ = M
    Z = 2F+U/(T-1)
    Z/(T-1)<1//2 || throw(DomainError(t,"Increase the Boutroux time"))
    E = (Z^2+U)/2
    Dh = (3Q+2*(F*(F+E/(T-1))+Q₁*C*E/(T-1)+E))/T
    Db = 2C*E/T
    Dh<1//25 && Db<1 || throw(DomainError(t,"The oblique tube did not close"))
    return (;Dh,Db,C)
end

function _legendre_state(L,t,third)
    K = parent(L.a)
    t = K(t)
    X = L.λ*t
    s,n,m = _boutroux_cell(L,t)
    j,l,d,θ = third ? (L.β-L.α,-L.α-L.β,K(0),K(0)) : (4L.γ,K(0),L.d,L.θ)
    (;Dh,Db,C) = _legendre_bounds(L,t,s,j,l,d,θ)
    a = _mid(s)
    p,r,χ = third ? _third_point(L,a,n,m) : (_legendre_point(L,a,n)...,K(0))
    δ = Dh+abs(s-a)
    P = abs(p)+1
    V = δ*(2P^3+abs(1+L.A)*P)/4
    W = δ*(abs(r)+V)
    W<1 || throw(DomainError(t,"Local Legendre enclosure is too wide"))
    p,r = _widen(p,W),_widen(r,V)
    third && (χ = _widen(χ,δ*P*sqrt(P^2+abs(L.A))/2))
    correction = _widen(_pv_beta(L,s,n,m),Db+C*Dh)
    G = 2d*θ*p+d^2+θ^2
    slope = r*sqrt(1+((1-p^2)*(correction+j*p+l*χ)/4+G/X)/(X*r^2))
    if third
        value = L.factor*(p+χ)
        derivative = L.k*value*slope/χ
    else
        ε = isodd(L.ray) ? -1 : 1
        value = (p+ε)/(p-ε)
        derivative = -2ε*L.k*slope/(p-ε)^2
    end
    all(isfinite,(value,derivative)) || throw(DomainError(t,"Singular physical coordinates"))
    return (;z=X/L.k,value,derivative,scaled=p,slope,correction,phase_error=Dh,correction_error=Db)
end
export piii_boutroux_state, pv_boutroux_state

"""
    piii_boutroux_state(t,L)
    pv_boutroux_state(t,L)

Finite-distance enclosure at X=exp(iφ)t, conditional on the specified
elliptic limits `L.shift` and `L.offset`. See legendre_matching.md for
their derivation from generic monodromy data. Require elliptic
distance above 0.44 from the limiting poles and turning points.
"""
piii_boutroux_state(t,L) = _legendre_state(L,t,true)
pv_boutroux_state(t,L) = _legendre_state(L,t,false)

export legendre_coordinates
"""
    legendre_coordinates(L;shift=L.shift,offset=L.offset)

Invert the two matching constants of a complete PIII or PV chart to
the two spectral combinations in `L.coordinates`. See legendre_matching.md for
their definitions and phase conventions.
"""
function legendre_coordinates(L;shift=L.shift,offset=L.offset)
    K = parent(L.a)
    i = K(im)
    πi = _pi(L.a)*i
    z,w = K(shift),K(offset)
    if hasproperty(L,:σ)
        a,b = i*(L.σ*L.a/2-L.b),i*L.a/2
        Ja = 2i*(L.σ*L.Ea-2L.Eb)
        l = πi-i*(w*a/8+z*Ja/16)
        h = (2πi*(i*z/4+a*(L.θ₀-L.θ+2)/4+b/2)-b*l)/a
        return exp(h),exp(l)
    end
    l = (8πi-2L.Ea*z-L.a*w)/8
    h = -πi*((z-L.b)/L.a+L.θ/2)-L.b*l/L.a
    return exp(l-πi*L.θ),exp(h)
end
