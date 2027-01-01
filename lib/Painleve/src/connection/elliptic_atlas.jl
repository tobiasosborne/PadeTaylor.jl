# Frozen affine coordinates at an elliptic read, not a frozen equation.
# The linear coefficient in the independent variable must be retained.
export pi_boutroux_atlas, pii_boutroux_atlas

struct _AffineSector{N,T}
    a::T
    b::T
    c::T
    exact::NTuple{3,_CB}
end
(e::_AffineSector{1})(z,u,v) = 6u^2+e.a*z+e.b
(e::_AffineSector{2})(z,u,v) = 2u^3+(e.a*z+e.b)*u+e.c
function _disc_equation(e::_AffineSector{N}) where N
    return _AffineSector{N,_CB}(e.exact...,e.exact)
end
_pole_field(e::_AffineSector{1},σ) = _FirstPole(e.a,e.b)
_pole_field(e::_AffineSector{2},σ) = _SimplePole(e,σ)
_nominal(f::_FirstPole,e::_AffineSector{1}) = _FirstPole(e.a,e.b)
_resonance(::_SimplePole{<:_AffineSector{2}}) = 4
function (f::_SimplePole{<:_AffineSector{2}})(z,(q,p))
    A = f.A
    B,C = (f.e.a*z+f.e.b)*A/2,f.e.a/2+f.e.c*A
    return A+q^2*(B+q*(C+q*p)), -B*C-q*(C^2+2B*p+3C*q*p+2q^2*p^2)
end

function _sector_atlas(::Val{N},r,a,b,step,factor;
                       c=zero(a),order=88,digits=42,tol=big"1e-14") where N
    exact = _to_box.((a,b,c))
    eq = _AffineSector{N,Complex{BigFloat}}(midpoint.(exact)...,exact)
    zeros = zero(Complex{BigFloat})
    y = _to_box.((r.scaled,r.slope))
    g = Germ(zeros,midpoint.(y);error=ballradius.(y))
    maker = CertifiedContinuation(;order,digits)
    A = Atlas(ODE(eq;order=2),g;maker,tol,scale=one(BigFloat))
    return (;atlas=A,centre=r.z,step,factor)
end

"""
    pi_boutroux_atlas(t,L;order=88,digits=42,tol=big"1e-14")

Start a certified PI atlas at an elliptic read, in units of the
local pole spacing. The physical point at coordinate d is
`centre + step*d` and the physical solution is `factor*atlas(d)`.
The returned centre, step and factor are balls.
"""
function pi_boutroux_atlas(t,L;kwargs...)
    K = parent(L.τ)
    t = K(t)
    r = pi_boutroux_state(t,L)
    ω = exp(2K(im)*_pi(t)*L.ray/5)
    X = exp(log(5t/4)/5)
    return _sector_atlas(Val(1),r,4/(5t),L.λ,ω/X,X^2/ω^2;kwargs...)
end

"""
    pii_boutroux_atlas(t,L;order=88,digits=42,tol=big"1e-14")

Start the analogous certified atlas for PII. The
displacement and solution use the same affine convention as
`pi_boutroux_atlas`.
"""
function pii_boutroux_atlas(t,L;kwargs...)
    K = parent(L.τ)
    t = K(t)
    r = pii_boutroux_state(t,L)
    ω = exp(2K(im)*_pi(t)*L.ray/3)
    X = exp(log(3t/2)/3)
    return _sector_atlas(Val(2),r,2/(3t),L.λ,ω/X,X/ω;c=2L.α/(3t),kwargs...)
end
function pii_boutroux_atlas(t,L::_ReflectedJacobi;kwargs...)
    K = parent(L.canonical.τ)
    t = K(t)
    r = pii_boutroux_state(t,L)
    ω = exp(-2K(im)*_pi(t)*L.canonical.ray/3)
    X = exp(log(3t/2)/3)
    return _sector_atlas(Val(2),r,2/(3t),conj(L.canonical.λ),ω/X,X/ω;c=2conj(L.canonical.α)/(3t),kwargs...)
end
