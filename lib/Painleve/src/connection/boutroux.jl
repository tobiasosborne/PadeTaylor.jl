# The marked lattice inside a PI sector. See boutroux.md.
export pi_boutroux

function _picard_fuchs(B,J,P,n)
    Δ = 8+27B^2
    R = abs(Δ)/(72*(1+abs(B)))
    D = abs(Δ)-54abs(B)*R-27R^2
    D>0 || throw(DomainError(B,"Discriminant too close"))
    M = (abs(J)+abs(P))*exp(R*(1//2+15/(2D)))
    a = [J,P/2]
    for k in 0:n-1
        push!(a,-(54B*k*(k+1)*a[end]+(27k*(k-1)+15//4)*a[end-1])/(Δ*(k+2)*(k+1)))
    end
    b = [2k*a[k+1] for k in 1:n+1]
    return (;R,D,M,a,b)
end

function _period_at(p,z)
    q = abs(z)/p.R
    q<1 || throw(DomainError(z,"Left the Picard–Fuchs disc"))
    return map((p.a,p.b)) do a
        v = last(a)
        for k in length(a)-1:-1:1
            v = v*z+a[k]
        end
        _widen(v,p.M*q^length(a)/(1-q))
    end
end

function _action_inverse(u,v)
    K = parent(u)
    d = imag(u*conj(v))
    Nemo.contains_zero(d) && throw(DomainError(d,"Degenerate cycles"))
    return K(-imag(v),-real(v))/d,K(imag(u),real(u))/d
end

function _transport_lattice(L,φ)
    K = parent(L.τ)
    R = parent(L.Ω)
    i = K(im)
    B = K(L.A)
    previous = zero(R)
    J = (zero(K),8i*_pi(i)/(5L.Ω))
    P = (K(L.Ω),L.τ*L.Ω)
    n = cld(precision(K)+24,3)
    w = 0//1
    count = 0
    while w<1
        count += 1
        count<=4096 || throw(DomainError(φ,"Use an angle farther from the sector boundary"))
        d₀ = exp(i*(5w*φ/4))
        polys = map((j,p)->_picard_fuchs(B,j,p,n),J,P)
        l = _action_inverse(d₀*P[1]/2,d₀*P[2]/2)
        r = first(polys).R/8
        step = 1//1
        while step>1-w
            step /= 2
        end
        C = one(R)
        for _ in 1:56
            ε = 5abs(φ)*step/4
            C = sum(abs(l[k])*(ε*abs(P[k])/2+15r*polys[k].M/(4polys[k].D)) for k in 1:2)
            if !(C<1//2)
                r /= 2
            elseif previous<r && sum(abs(l[k])*(abs(real(d₀*J[k]))+ε*abs(J[k])) for k in 1:2)<(1-C)*r
                break
            end
            step /= 2
            step>1//2^40 || throw(DomainError(φ,"Boutroux continuation stalled"))
        end
        w += step
        d = exp(i*(5w*φ/4))
        z = zero(K)
        for _ in 1:ceil(Int,log2(precision(K)))+1
            (j,u),(h,v) = map(p->_period_at(p,z),polys)
            a,b = _action_inverse(d*u/2,d*v/2)
            z = _mid(z-a*real(d*j)-b*real(d*h))
        end
        abs(z)<r || throw(DomainError(φ,"Boutroux Newton step left the contraction disc"))
        points = map(p->_period_at(p,z),polys)
        previous = sum(abs(l[k])*abs(real(d*points[k][1])) for k in 1:2)/(1-C)
        Bnew = _mid(B+z)
        # Keep the periods at the exact same expansion centre for the
        # next step. Include the rounding of B+z in the new evaluation.
        J,P = let v=map(p->_period_at(p,Bnew-B),polys)
            first.(v),last.(v)
        end
        previous += abs(Bnew-(B+z))
        B = Bnew
    end
    center = _widen(B,previous)
    a = map(J,P) do j,p
        _period_at(_picard_fuchs(B,j,p,n),center-B)
    end
    Ω,c = map(v->exp(-i*φ/4)*last(v),a)
    JΩ,Jc = map(v->exp(5i*φ/4)*first(v),a)
    τ = c/Ω
    imag(τ)>0 && Nemo.contains_zero(real(JΩ)) && Nemo.contains_zero(real(Jc)) ||
        throw(DomainError(φ,"Unresolved Boutroux conditions"))
    A = center*exp(3i*φ/2)
    return (;Ω,c,τ,A,JΩ,Jc,steps=count)
end

"""
    pi_boutroux(s,φ; ray=0,bits=256)

Marked elliptic lattice, translate and first Hamiltonian correction
of PI from its Stokes data at angle φ (radians) relative to symmetry
ray 2π ray/5. Requires |φ|<π/5. The scaled elliptic variable is
exp(iφ)t−shift where z=exp(i(φ+2π ray/5)) (5t/4)^(4/5).
"""
function pi_boutroux(s,φ;ray::Integer=0,bits=256)
    L = _boutroux_lattice(bits)
    K,R = parent(L.τ),parent(L.Ω)
    i,π₁ = K(im),_pi(L.τ)
    φ = R(φ)
    abs(φ)<π₁/5 || throw(DomainError(φ,"Use an interior direction"))
    λ = exp(i*φ)
    M = _transport_lattice(L,φ)
    s1,s4 = (K(s[mod1(j-2ray,5)]) for j in (2,5))
    Nemo.contains_zero(s1*s4) && throw(DomainError(s,"The elliptic branch needs two nonzero shears"))
    a,b = M.Ω-2M.c,M.Ω-M.c
    l = _ellog(s4/s1)
    shift = (a*_ellog(i*s1)+b*l)/(2π₁*i)
    offset = -8λ*l/(5a)-2(M.JΩ-2M.Jc)*shift/a
    nome = exp(2π₁*i*M.τ)
    return (;M...,λ,φ,shift,offset,nome,ray=mod(ray,5))
end

function _boutroux_cell(L,t)
    s = L.λ*t-L.shift
    u = s/L.Ω
    m = round(BigInt,BigFloat(imag(u)/imag(L.τ)))
    n = round(BigInt,BigFloat(real(u-m*L.τ)))
    return s-n*L.Ω-m*L.c,n,m
end

function _boutroux_beta(L,s,n,m)
    return L.offset+8L.λ*_theta_derivative(L,s)/5-2L.JΩ*s/L.Ω-2(n*L.JΩ+m*L.Jc)
end

# Global bounds on the torus with discs about the four half periods
# removed. Only the values at the three finite branch points are needed.
function _elliptic_clearance(L,s,r;zero_regular=false)
    Ω,c,τ,λ = L.Ω,L.c,L.τ,L.λ
    h = abs(Ω)*imag(τ)
    h>1 && abs(real(τ))<1 &&
        all(z->abs(z)>2,(Ω,c,c-Ω,c+Ω)) ||
        throw(DomainError(s,"Unresolved lattice separation"))
    abs(imag(s/Ω))<imag(τ) && abs(real(s/Ω))<2 ||
        throw(DomainError(s,"Unresolved lattice reduction"))
    for j in -2:2, k in -7:7
        zero_regular && isodd(j) && iseven(k) && continue
        abs(2s-j*c-k*Ω)>2r || throw(DomainError(s,"Move away from the pole or turning point"))
    end
    return h
end

function _boutroux_bounds(L,t,s)
    R = parent(real(L.Ω))
    Ω,c,λ = L.Ω,L.c,L.λ
    A,T = abs(L.A),real(t)
    T>100 && A<3//5 || throw(DomainError(t,"Unresolved time or lattice"))
    h = _elliptic_clearance(L,s,49//100)
    d = R(9//20)
    κ = 8*_pi(λ)/(5abs(Ω)*h)
    B = 1+abs(L.offset)+8/(5d)+6A*d/5+8/(30d)+
        2κ*(d+abs(imag(t-conj(λ)*L.shift))+R(26//25))
    V = 15/(8abs(8λ^3+27L.A^2))
    pmax,pmin = inv((19d/20)^2),inv((21d/20)^2)
    rmin = R(19//10)/(21d/20)^3
    function norms(p,m)
        C = (8p+6A)/5
        U = V*(32p^2/5+24A*p/5+32//15)
        f = B/(2m^2)+2p/(5m)
        g = B/5+C*f
        Q = U*B/m+V*B^2+64V*p/25
        Q₁ = U/m+2V*B
        Q₂ = 2p/(5m)
        return (C,inv(m^2),f,g,Q,Q₁,Q₂)
    end
    M = norms(pmax,rmin)
    maxbound(x,y) = R(max(BigFloat(x,RoundUp),BigFloat(y,RoundUp)))
    for a in (Ω,c,Ω+c)
        e,_ = _elliptic_point(L,a/2)
        D = abs(3e^2+λ/2)
        abs(e)<pmin && D>0 || throw(DomainError(e,"Unresolved half period"))
        p = abs(e)+D/(pmin-abs(e))
        m = D*rmin/(pmax+abs(e))^2
        M = map(maxbound,M,norms(p,m))
    end
    return _primitive_bounds(M,B,T)
end

function _primitive_bounds(M,B,T)
    C,Z,F,G,Q,Q₁,Q₂ = M
    B*Z/(T-1)<1//2 || throw(DomainError(T,"Increase the Boutroux time"))
    E = (B*Z)^2/2
    H,J = F+E/(T-1),G+C*E/(T-1)
    Dh = (3Q+2*(F*H+Q₁*J+E))/T
    Db = (3B*Q₂+2*(G*H+Q₂*J+C*E))/T
    Dh<1//25 && Db<1 || throw(DomainError(T,"The oblique tube did not close"))
    return (;Dh,Db,C)
end

export pi_boutroux_state
"""
    pi_boutroux_state(t,L)

Enclose (y,y′) on the interior ray with `L=pi_boutroux(s,φ)`.
The time t can vary in a fixed-width horizontal strip. Requires
a distance above 0.49 from every pole and turning point in the
limiting elliptic variable. Returns the scaled state, the first
Hamiltonian correction Y, and bounds on the two matching errors.
"""
function pi_boutroux_state(t,L)
    K = parent(L.Ω)
    t = K(t)
    s,n,m = _boutroux_cell(L,t)
    (;Dh,Db,C) = _boutroux_bounds(L,t,s)
    p,w = _elliptic_point(L,_mid(s))
    δ = Dh+abs(s-_mid(s))
    M = 6*(abs(p)+1)^2+1
    W = abs(w)+δ*M
    δ*W<1 || throw(DomainError(t,"Local elliptic enclosure is too wide"))
    scaled,r = _widen(p,δ*W),_widen(w,δ*M)
    correction = _widen(_boutroux_beta(L,s,n,m),Db+C*Dh)
    slope = r*sqrt(1+correction/(L.λ*t*r^2))
    ω = exp(2K(im)*_pi(t)*L.ray/5)
    x = exp(4log(5t/4)/5)
    value = sqrt(x)*scaled/ω^2
    derivative = exp(3log(x)/4)*slope/ω^3
    all(isfinite,(value,derivative)) || throw(DomainError(t,"Unresolved elliptic read"))
    return (;z=ω*L.λ*x,value,derivative,scaled,slope,correction,phase_error=Dh,correction_error=Db)
end

export pi_boutroux_pole
"""
    pi_boutroux_pole(L,n,m)

Prove and enclose a double pole of PI in the time disc of radius
1/2 about (shift+nΩ+m c)/λ. A convenient cell near a given large
time t is returned by `pi_boutroux_pole(L,t)`. The indices label
the limiting lattice, without numbering poles at the origin.
"""
function pi_boutroux_pole(L,n::Integer,m::Integer)
    K = parent(L.Ω)
    t = conj(L.λ)*(L.shift+n*L.Ω+m*L.c)
    T = real(t)-1//2
    T>100 && abs(L.A)<3//5 || throw(DomainError(n,"Use a more distant cell"))
    h = K(99//200)
    a = pi_boutroux_state(t+conj(L.λ)*h,L)
    p,_ = _elliptic_point(L,h)
    err = _elliptic_pole_error(L.λ,a,h,T,inv(sqrt(a.scaled)),inv(sqrt(p)),n)
    time = _widen(t,err)
    ω = exp(2K(im)*_pi(t)*L.ray/5)
    position = ω*L.λ*exp(4log(5time/4)/5)
    return (;position,time,n,m,multiplicity=2,shift_error=err)
end
function pi_boutroux_pole(L,t)
    _,n,m = _boutroux_cell(L,parent(L.Ω)(t))
    return pi_boutroux_pole(L,n,m)
end

export pi_boutroux_stokes, pi_boutroux_germ

"""
    pi_boutroux_stokes(L; shift=L.shift,offset=L.offset)

Invert both elliptic constants to the full PI Stokes tuple.
The marked lattice can come from `pi_boutroux` or
`pi_elliptic_parameters`. Use `inverse_monodromy` on this tuple
to enter the bulk.
"""
function pi_boutroux_stokes(L;shift=L.shift,offset=L.offset)
    K = parent(L.τ)
    i,π₁ = K(im),_pi(L.τ)
    z,B = K(shift),K(offset)
    if hasproperty(L,:H)
        a,b = -i*L.H,(L.Ω-i*L.H)/2
        λ,J = one(K),-16π₁*i/(5L.Ω)
    else
        a,b = L.Ω-2L.c,L.Ω-L.c
        λ,J = L.λ,L.JΩ-2L.Jc
    end
    l = -5*(a*B+2J*z)/(8λ)
    s₁ = -i*exp((2π₁*i*z-b*l)/a)
    s₄ = s₁*exp(l)
    s₂,s₃ = (-i*s₄-1)/s₁,(-i*s₁-1)/s₄
    s₀ = i*(1+s₂*s₃)
    s = (s₀,s₁,s₂,s₃,s₄)
    all(isfinite,s) || throw(DomainError(z,"Unresolved PI monodromy"))
    return ntuple(j->s[mod1(j+2L.ray,5)],5)
end

"""
    pi_boutroux_germ(z,L)

Physical PI germ at the BigFloat point z from the oblique elliptic
parameters L. Convert that exact point back to time before evaluation.
"""
function pi_boutroux_germ(z,L)
    x = Complex{BigFloat}(z)
    K = parent(L.τ)
    ω = exp(2K(im)*_pi(L.τ)*L.ray/5)
    v = K(x)/(ω*L.λ)
    real(v)>0 || throw(DomainError(z,"Use a point on the selected ray"))
    t = 4exp(5log(v)/4)/5
    return _enclosed_germ(x,pi_boutroux_state(t,L))
end
