# The generic elliptic end of homogeneous PII. See pii_elliptic.md.
export pii_boutroux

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
    pii_boutroux(s,φ; ray=0,bits=256)

Elliptic connection parameters of PII(0) for 2π/3 < φ < π,
relative to the rotation ω=exp(2πi ray/3). The rotated solution is
ω y(ωx). Requires nonzero s₃ and 1−s₁s₃ in the σ₂ gauge of
Its and Kapaev. The input is in the gauge of `stokes`.
"""
function pii_boutroux(s,φ;ray::Integer=0,bits=256)
    K,R = Nemo.AcbField(bits),Nemo.ArbField(bits)
    i,π₁ = K(im),Nemo.const_pi(R)
    φ = R(φ)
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
    return (;L...,λ,φ,shift,offset,nome,τ,Ω=L.a,c=L.b,ray=mod(ray,3))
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
