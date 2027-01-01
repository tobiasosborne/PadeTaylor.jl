# The marked PIV periods by Gauss hypergeometric continuation.
# See piv_elliptic.md for the two action cycles and error bounds.
export piv_boutroux_lattice

function _piv_hyperbasis(K)
    n = 4*precision(K)+40
    c,d = one(K),3log(K(3))
    f,g = [c],[d]
    for j in 0:n-2
        c *= ((3j+1)*(3j+2))//(9*(j+1)^2)
        d += 2//(j+1)-3//(3j+1)-3//(3j+2)
        push!(f,c)
        push!(g,c*d)
    end
    ring,_ = Nemo.polynomial_ring(K,"x";cached=false)
    P,Q = ring(f),ring(g)
    return P,Q,Nemo.derivative(P),Nemo.derivative(Q)
end
function _piv_periods(A,λ,pol)
    K = parent(A)
    i = K(im)
    π₁ = _pi(A)
    z = 27A/8
    reflect = real(z)>1//2
    x = reflect ? 1-z : z
    ρ = abs(x)
    ρ<4//5 || throw(DomainError(x,"Hypergeometric expansion outside its disc"))
    n = Nemo.degree(pol[1])+1
    b = 4ρ^(n-1)*(n+1)/(1-ρ)^2
    f,g,df,dg = map(p->_widen(Nemo.evaluate(p,x),b),pol)
    h = sqrt(K(3))/(2π₁)
    F = h*(g-f*log(x))
    dF = h*(f/x+df*log(x)-dg)
    fa,fb,da,db = reflect ? (F,f,dF,df) : (f,F,df,dF)
    a = -i*π₁*fa/λ
    b = π₁*sqrt(K(3))*fb/λ
    J = -9i*π₁*A*(1-z)*da*λ^2
    Jb = 9π₁*sqrt(K(3))*(A-8//27)*z*db*λ^2
    return (;λ,A,a,b,J,Jb,Ω=a,c = b,τ = b/a,nome = exp(2π₁*i*b/a))
end

"""
    piv_boutroux_lattice(φ;bits=256)

Certified Boutroux constant, periods and actions of PIV in the
sector 0<|φ|<π/4 in the quartic spectral convention. The elliptic
function is λ³ A/(℘(s)−λ²/3) with λ=exp(iφ).
"""
function piv_boutroux_lattice(φ;bits=256)
    K,R = Nemo.AcbField(bits),Nemo.ArbField(bits)
    φ = R(φ)
    0<abs(φ)<Nemo.const_pi(R)/4 || throw(DomainError(φ,"Use an interior direction"))
    λ = exp(K(im)*φ)
    pol = _piv_hyperbasis(K)
    A = K(4//27)
    for _ in 1:15
        L = _piv_periods(A,λ,pol)
        u,v = _action_inverse(2λ^3*L.a,2λ^3*L.b)
        A = _mid(A-u*real(L.J)-v*real(L.Jb))
    end
    L = _piv_periods(A,λ,pol)
    u,v = _action_inverse(2λ^3*L.a,2λ^3*L.b)
    δ = R(2)^(-bits+30)
    M = _piv_periods(_widen(A,δ),λ,pol)
    C = 2*(abs(u)*abs(M.a-L.a)+abs(v)*abs(M.b-L.b))
    E = abs(u*real(L.J)+v*real(L.Jb))
    C<1 && E<(1-C)*δ || throw(DomainError(φ,"No certified PIV action root"))
    L = _piv_periods(_widen(A,E/(1-C)),λ,pol)
    0<real(L.A)<8//27 && imag(L.τ)>0 &&
        Nemo.contains_zero(real(L.J)) && Nemo.contains_zero(real(L.Jb)) ||
        throw(DomainError(φ,"Unresolved PIV lattice"))
    return L
end

export piv_boutroux, piv_boutroux_leading

"""
    piv_boutroux(e, data, φ; ray=0,bits=256)

Elliptic connection of PIV in the sectors 0<|φ|<π/4 relative to
ω=i^ray, using the
adjacent products of `stokes(e,...)`. The normalized elliptic
argument is (x/ω)²/2−shift. The two constants are shift and offset.
See piv_elliptic.md for the change of spectral frame.
"""
function piv_boutroux(e::Equation{4},data,φ;ray::Integer=0,bits=256)
    L = piv_boutroux_lattice(φ;bits)
    K = parent(L.λ)
    λ,π₁,i = L.λ,_pi(L.λ),K(im)
    α,β = K.(parameters(e))
    ray = mod(ray,4)
    indices = (mod1(2+ray,4),mod1(3+ray,4))
    twist = map(j->j==4 ? exp(-2π₁*i*α) : one(i),indices)
    P,Q = map((j,d)->1+d*K(data.products[j]),indices,twist)
    α = (-1)^ray*α
    M = -α-1//2
    H = P*Q-1
    v = φ<0 ? P : Q
    Nemo.contains_zero(H*v) && throw(DomainError(data,"Degenerate PIV elliptic data"))
    l = φ<0 ? _ellog(P) : -_ellog(Q)
    a,b = λ*L.a,λ*L.b
    J,Jb = L.J/λ^2,L.Jb/λ^2
    shift = (a*_ellog(H)-b*l)/(2π₁*i)+(M-1)*b/3
    offset = 4l/a+(2-2M)*(4π₁*i/(3a)-2//3)+2-2J*shift/a
    return (;L...,a,b,J,Jb,Ω=a,c=b,shift,offset,α,β,lower=φ<0,indices,twist,ω=i^ray)
end

function _piv_point(L,s)
    P,r = _elliptic_point(L,s)
    p = L.A/(P-1//3)
    return p,-r*p^2/L.A
end
function _piv_beta(L,s,n,m)
    return L.offset+2*(_theta_derivative(L,s-L.b/3)+_theta_derivative(L,s+L.b/3))-
        2L.J*s/L.a-2(n*L.J+m*L.Jb)
end
function _piv_cell(L,t)
    s = L.λ^2*t-L.shift
    u = s/L.a
    m = round(BigInt,BigFloat(imag(u)/imag(L.τ)))
    n = round(BigInt,BigFloat(real(u-m*L.τ)))
    return s-n*L.a-m*L.b,n,m
end

"""
    piv_boutroux_leading(t,L)

The limiting elliptic value, derivative and energy correction
at x=ω exp(iφ)√(2t) for L from `piv_boutroux`. Their balls include
evaluation error only, with no bound here on the finite-t remainder.
"""
function piv_boutroux_leading(t,L)
    K = parent(L.Ω)
    t = K(t)
    s,n,m = _piv_cell(L,t)
    scaled,slope = _piv_point(L,s)
    return (;z=L.ω*L.λ*sqrt(2t),scaled,slope=L.ω^2*slope,correction=L.ω^2*_piv_beta(L,s,n,m))
end

# A boundary estimate on the normalized torus. The excluded centres
# are the four zeros of r and the two poles of p.
function _piv_geometry(L,s)
    a,b = L.a,L.b
    h = abs(a)*imag(L.τ)
    h>2 && abs(a)>2 && abs(real(L.τ))<2 ||
        throw(DomainError(s,"Unresolved lattice separation"))
    abs(imag(s/a))<imag(L.τ) && abs(real(s/a))<3 ||
        throw(DomainError(s,"Unresolved cell reduction"))
    points = (b/3,-b/3,zero(a),a/2,b/2,(a+b)/2)
    for c in points, m in -2:2, n in -10:10
        abs(s-c-m*b-n*a)>7//25 || throw(DomainError(s,"Move away from the pole or turning point"))
        for q in points
            c===q && m==0 && n==0 && continue
            abs(q-c-m*b-n*a)>14//25 || throw(DomainError(s,"Overlapping elliptic holes"))
        end
    end
    return points,4*_pi(a)/(abs(a)*h)
end

function _piv_local(L,s,δ)
    p,r = _piv_point(L,s)
    d = abs(2p^3+6p^2+4p+2L.A)
    u = 2δ*(abs(r)+δ*d)
    P = abs(p)+u
    M = d+u*(6P^2+12P+4)
    V = δ*M
    δ*(abs(r)+V)<u || throw(DomainError(s,"Refine the PIV boundary mesh"))
    C = abs(-2p^2-4p-6L.A)+4u*(P+1)
    return (;p,r,u,P,V,C)
end

function _piv_bounds(L,t,s,tiles)
    R = parent(real(t))
    T = real(t)
    T>100 && tiles>0 || throw(DomainError(t,"Need a large positive time and a positive mesh size"))
    points,κ = _piv_geometry(L,s)
    λ = L.λ^2
    d = R(6//25)
    δ = _pi(s)*d/tiles
    θ = conj(λ)
    B₀ = zero(BigFloat)
    arcs = NTuple{3,_AR}[]
    for (j,c) in enumerate(points), k in 1:tiles
        x = c+d*exp(parent(s)(im)*_pi(s)*((2k-1)//tiles))
        (;P,V,C,r) = _piv_local(L,x,δ)
        m = abs(r)-V
        m>0 || throw(DomainError(s,"Refine the PIV boundary mesh to exclude turning points"))
        push!(arcs,(P,m,C))
        if j<=2
            y = _piv_beta(L,x,0,0)+2*parent(s)(im)*κ*θ*imag(θ*x)
            B₀ = max(B₀,BigFloat(abs(y)+δ*(C+2κ),RoundUp))
        end
    end
    B = R(B₀)+1+2κ*(abs(imag(t-θ*L.shift))+1)
    A,α,β = abs(L.A),abs(L.α),abs(L.β)
    V = 3/(16A*abs(8-27L.A))
    peaks = zeros(BigFloat,8)
    for (p,m,C) in arcs
        Y = B+2α*p
        Z = (p*Y+β/(2*(T-1)))/m^2
        f = p*Y/(2m^2)+p/(2m)
        g = B/2+C*f
        U = V*p*(4p^2+40p/3+abs(32//3-12L.A))
        U₁ = 4U/3+(p^2+2p)/(6A)
        Q = (U*B+α*U₁)/m+V*(B^2+4p^2+32p/3+8α*B/3)
        Q₁ = U/m+2V*B+8α*V/3
        Q₂ = p/(2m)
        for (i,x) in enumerate((C,Z,f,g,Q,Q₁,Q₂*Y,Q₂))
            peaks[i] = max(peaks[i],BigFloat(x,RoundUp))
        end
    end
    C,Z,F,G,Q,Q₁,Qg,Q₂ = R.(peaks)
    Z/(T-1)<1//2 || throw(DomainError(t,"Increase the Boutroux time"))
    E = Z^2/2+β*R(maximum(p->BigFloat(inv(p[2]^2),RoundUp),arcs))/4
    H,J = F+E/(T-1),G+C*E/(T-1)
    Dh = (3Q+2*(F*H+Q₁*J+E))/T
    Db = (3Qg+2*(G*H+Q₂*J+C*E))/T
    Dh<1//25 && Db<1 || throw(DomainError(t,"The PIV tube did not close"))
    return (;Dh,Db,C)
end

export piv_boutroux_state
"""
    piv_boutroux_state(t,L;tiles=128)

Enclose the PIV state at x=ω exp(iφ)√(2t) from its Stokes products.
The return includes Q=q/x, W=q′/x² and the first energy correction.
Requires a large time and clearance from the elliptic poles and
turning points. See piv_elliptic.md for the two primitive bounds.
"""
function piv_boutroux_state(t,L;tiles::Integer=128)
    K = parent(L.a)
    t = K(t)
    T = L.λ^2*t
    s,n,m = _piv_cell(L,t)
    (;Dh,Db,C) = _piv_bounds(L,t,s,tiles)
    δ = parent(real(t))(BigFloat(Dh+abs(s-_mid(s)),RoundUp))
    (;p,r,u,V) = _piv_local(L,_mid(s),δ)
    scaled,w = _widen(p,u),_widen(r,V)
    correction = _widen(_piv_beta(L,s,n,m),Db+C*Dh)
    slope = w*sqrt(1+(scaled*(correction-2L.α*scaled)-L.β/(2T))/(T*w^2))
    z = L.ω*L.λ*sqrt(2t)
    slope *= L.ω^2
    correction *= L.ω^2
    value,derivative = z*scaled,z^2*slope
    all(isfinite,(value,derivative)) || throw(DomainError(t,"Unresolved PIV state"))
    return (;z,value,derivative,scaled,slope,correction,phase_error=Dh,correction_error=Db)
end

export piv_boutroux_products, piv_boutroux_germ

"""
    piv_boutroux_products(L;shift=L.shift,offset=L.offset)

Invert both constants to the adjacent PIV products with Julia
indices `L.indices` (default 2 and 3). Use `indices=L.indices` with `inverse_monodromy`.
"""
function piv_boutroux_products(L;shift=L.shift,offset=L.offset)
    K = parent(L.a)
    i,π₁ = K(im),_pi(L.a)
    M = -L.α-1//2
    z,Y = K(shift),K(offset)
    c = 4π₁*i/(3L.a)-2//3
    l = (L.a*(Y-2-(2-2M)*c)+2L.J*z)/4
    H = exp((2π₁*i*(z-(M-1)*L.b/3)+L.b*l)/L.a)
    F,G = L.lower ? (exp(l),(1+H)*exp(-l)) : ((1+H)*exp(l),exp(-l))
    all(isfinite,(F,G)) || throw(DomainError(z,"Unresolved PIV products"))
    return (F-1)/L.twist[1],(G-1)/L.twist[2]
end

"""
    piv_boutroux_germ(z,L;kwargs...)

Read the physical germ at the BigFloat point z via the PIV elliptic
connection, including the inverse time map in the enclosure.
"""
function piv_boutroux_germ(z,L;kwargs...)
    x = Complex{BigFloat}(z)
    v = parent(L.a)(x)/(L.ω*L.λ)
    real(v)>0 || throw(DomainError(z,"Use a point on the selected ray"))
    return _enclosed_germ(x,piv_boutroux_state(v^2/2,L;kwargs...))
end

export piv_boutroux_pole
"""
    piv_boutroux_pole(L,n,m;residue=1,tiles=128)
    piv_boutroux_pole(L,t;residue=1,tiles=128)

Enclose the unique PIV pole within 1/20 in t of the marked pole
(shift+n a+m b−residue b/3)/λ². The second form selects a cell near t.
"""
function piv_boutroux_pole(L,n::Integer,m::Integer;residue::Integer=1,tiles=128)
    residue in (-1,1) || throw(DomainError(residue,"PIV residue must be ±1"))
    σ = Int(residue)
    t = (L.shift+n*L.a+m*L.b-σ*L.b/3)/L.λ^2
    T = real(t)-1
    abs(L.A)<7//20 && T>100 || throw(DomainError(t,"Use a more distant regular lattice"))
    h = σ*29//100
    a = piv_boutroux_state(t+h/L.λ^2,L;tiles)
    p,_ = _piv_point(L,h-σ*L.b/3)
    q,q₀ = inv(a.scaled),inv(p)
    real(-σ*q^2*L.ω^2*a.slope)>0 || throw(DomainError(n,"Unresolved entrance sign"))
    G = abs(L.ω^2*a.correction-2σ/q)+4
    ε = (2+2abs(L.α)+abs(L.β)+G)/T
    err = 4*(abs(q-q₀)+ε)
    err<1//100 || throw(DomainError(n,"Unresolved pole tube"))
    time = _widen(t,5*err/4)
    position = L.ω*L.λ*sqrt(2time)
    return (;position,time,n,m,multiplicity=1,residue=σ,shift_error=5*err/4)
end
function piv_boutroux_pole(L,t;kwargs...)
    _,n,m = _piv_cell(L,parent(L.a)(t))
    return piv_boutroux_pole(L,n,m;kwargs...)
end
