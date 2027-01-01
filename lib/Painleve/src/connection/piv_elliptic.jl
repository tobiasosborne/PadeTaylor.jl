# The marked PIV periods by Gauss hypergeometric continuation.
# See piv_elliptic.md for the two action cycles and error bounds.
export piv_boutroux_lattice

function _piv_hyperbasis(K)
 n=4*precision(K)+40
 c,d=one(K),3log(K(3))
 f,g=[c],[d]
 for j in 0:n-2
  c *= ((3j+1)*(3j+2))//(9*(j+1)^2)
  d += 2//(j+1)-3//(3j+1)-3//(3j+2)
  push!(f,c)
  push!(g,c*d)
 end
 ring,_=Nemo.polynomial_ring(K,"x";cached=false)
 P,Q=ring(f),ring(g)
 return P,Q,Nemo.derivative(P),Nemo.derivative(Q)
end
function _piv_periods(A,λ,pol)
 K=parent(A)
 i=K(im)
 π₁=_pi(A)
 z=27A/8
 reflect=real(z)>1//2
 x=reflect ? 1-z : z
 ρ=abs(x)
 ρ<4//5 || throw(DomainError(x,"Hypergeometric expansion outside its disc"))
 n=Nemo.degree(pol[1])+1
 b=4ρ^(n-1)*(n+1)/(1-ρ)^2
 f,g,df,dg=map(p->_widen(Nemo.evaluate(p,x),b),pol)
 h=sqrt(K(3))/(2π₁)
 F=h*(g-f*log(x))
 dF=h*(f/x+df*log(x)-dg)
 fa,fb,da,db=reflect ? (F,f,dF,df) : (f,F,df,dF)
 a=-i*π₁*fa/λ
 b=π₁*sqrt(K(3))*fb/λ
 J=-9i*π₁*A*(1-z)*da*λ^2
 Jb=9π₁*sqrt(K(3))*(A-8//27)*z*db*λ^2
 return (;λ,A,a,b,J,Jb,Ω=a,c=b,τ=b/a,nome=exp(2π₁*i*b/a))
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
