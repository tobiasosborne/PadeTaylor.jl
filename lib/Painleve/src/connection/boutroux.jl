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
