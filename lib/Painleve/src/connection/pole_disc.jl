# Regular first order systems across a movable pole. See pole_disc.md.
export PoleDisc, pole_disc, reciprocal_enclosure, elliptic_disc

const _CB = ComplexBall{BigFloat}
_ball_sqrt(x) = real(x).hi < 0 ? im*sqrt(-x) : sqrt(x)

# Fields return (q′,p′). The first component is affine in p.
struct _FirstPole{A,B}
    a::A
    b::B
end
function (f::_FirstPole)(z,(q,p))
    d = f.a*z + f.b
    H = d+f.a*q+4q^2*p
    return 1+q^4*H/4, -q*(d+2f.a*q+12q^2*p)*H/16
end

struct _SimplePole{E,A}
    e::E
    A::A
end
function (f::_SimplePole{<:Equation{2}})(z,(q,p))
    A = f.A
    B,C = z*A/2,only(parameters(f.e))*A+1//2
    return A+q^2*(B+q*(C+q*p)), -B*C-q*(C^2+2B*p+3C*q*p+2q^2*p^2)
end
function (f::_SimplePole{<:Equation{3}})(z,(q,p))
    α,β,γ,δ = parameters(f.e)
    A = f.A
    B = (1+α/A)/z
    return A+q*(B+q*p), -(B+1/z)*p-q*p^2-β/z-δ*q
end
function (f::_SimplePole{<:Equation{4}})(z,(q,p))
    α,β = parameters(f.e)
    A = f.A
    B,C = 2A*z,2-2A*α
    return A+q*(B+q*(C+q*p)), -C^2/2-β-(B+2C*q)*p-3q^2*p^2/2
end
function (f::_SimplePole{<:Equation{5}})(z,(q,p))
    α,β,γ,δ = parameters(f.e)
    F = f.A/z
    v = F+q*p
    dp = -p^2/2-p/z-(2F*p+q*p^2+F^2*(3-q)/2)/(1-q)-
         β*(1-q)^2/z^2-γ/z-δ*(1+q)/(1-q)
    return v,dp
end
function (f::_SimplePole{<:Equation{6}})(z,(q,p))
    α,β,γ,δ = parameters(f.e)
    L = z*(z-1)
    F = f.A/L
    v = F+q*p
    a,b = 1-q,1-z*q
    D = β*z+γ*(z-1)/a^2+δ*L/b^2
    dp = -p^2/2-(2z-1)*p/L-v/b-a*b*D/L^2-
         ((2F*p+q*p^2)*(1/a+z/b)+F^2*(z+1/a+z^2/b))/2
    return v,dp
end

_pole_field(::Equation{1},σ) = _FirstPole(1,0)
_pole_field(e::Union{Equation{2},Equation{4}},σ) = _SimplePole(e,σ)
_pole_field(e::Equation{3},σ) = _SimplePole(e,σ*_ball_sqrt(_CB(parameters(e)[3])))
_pole_field(e::Union{Equation{5},Equation{6}},σ) = _SimplePole(e,σ*_ball_sqrt(2*_CB(parameters(e)[1])))
# On the coalescence loci the two simple-pole families give one
# double pole. Here q is an inverse square root.
struct _DoublePole{E,A,Z}
    e::E
    A::A
    anchor::Z
end
function (f::_DoublePole{<:Equation{3}})(z,(q,p))
    _,β,_,δ = parameters(f.e)
    A = f.A/sqrt(z/f.anchor)
    return A+q/(2z)+q^2*p, -3p/(2z)-q*p^2-β*q/(2z)-δ*q^3/2
end
function (f::_DoublePole{<:Equation{5}})(z,(q,p))
    _,β,γ,δ = parameters(f.e)
    a = 1-q^2
    D = β*a^2/z^2+γ/z+δ*(1+q^2)/a
    return p,-2q*p^2/a-p/z-q*D/2
end
function (f::_DoublePole{<:Equation{6}})(z,(q,p))
    _,β,γ,δ = parameters(f.e)
    L = z*(z-1)
    a,b = 1-q^2,1-z*q^2
    D = β*z+γ*(z-1)/a^2+δ*L/b^2
    return p,-q*p^2*(1/a+z/b)-((2z-1)/L+q^2/b)*p-q*a*b*D/(2L^2)
end
function _regular_field(e,σ,z)
    if e isa Equation{3} && iszero(parameters(e)[3])
        return _DoublePole(e,_ball_sqrt(parameters(e)[1]/(2*_CB(z))),_CB(z))
    elseif e isa Union{Equation{5},Equation{6}} && iszero(parameters(e)[1])
        return _DoublePole(e,nothing,nothing)
    end
    return _pole_field(e,σ)
end
_multiplicity(::_DoublePole) = 2
_resonance(::_DoublePole{<:Equation{3}}) = 2
_resonance(::_DoublePole) = 0

_multiplicity(::_FirstPole) = 2
_multiplicity(::_SimplePole) = 1
_resonance(::_FirstPole) = 6
_resonance(::_SimplePole{<:Equation{2}}) = 4
_resonance(::_SimplePole{<:Equation{3}}) = 2
_resonance(::_SimplePole{<:Equation{4}}) = 3
_resonance(::_SimplePole) = 1

struct _PoleModel{F,T} <: PadeTaylor.ValidatedApproximation
    field::F
    solution::T
    features::Vector{PadeTaylor.Feature}
end
function reciprocal_enclosure(a::_PoleModel,z)
    q,p = enclose_state(a.solution,z)
    return q^_multiplicity(a.field)
end
function PadeTaylor.enclose_state(a::_PoleModel,z)
    y = enclose_state(a.solution,z)
    q = first(y)
    v = first(a.field(_CB(z),y))
    m = _multiplicity(a.field)
    return inv(q^m), -m*v/q^(m+1)
end
PadeTaylor.enclosure(a::_PoleModel,z) = inv(reciprocal_enclosure(a,z))
PadeTaylor.homogeneous(a::_PoleModel,z) = (one(Complex{BigFloat}),midpoint(reciprocal_enclosure(a,z)))
(a::_PoleModel)(z) = inv(last(homogeneous(a,z)))
PadeTaylor.singularities(a::_PoleModel) = a.features
const _PoleChart = Chart{<:Affine,<:_PoleModel}
reciprocal_enclosure(c::_PoleChart,z) = reciprocal_enclosure(c.approximant,z)
PadeTaylor.enclosure(c::_PoleChart,z) = enclosure(c.approximant,z)
PadeTaylor.enclose_state(c::_PoleChart,z) = enclose_state(c.approximant,z)
PadeTaylor.value_scale(::_PoleChart) = 1
function PadeTaylor.chordal_error_at(c::_PoleChart,z,s=1)
    s>0 || throw(DomainError(s))
    isinf(s) && return error_at(c,z)
    S = Ball{BigFloat}(s)
    r = reciprocal_enclosure(c,z)
    u = inv(midpoint(r))
    # Bound both the homogeneous read and the rounded scalar reciprocal.
    # In reciprocal coordinates the chordal metric is at most s² |Δr|.
    e = ballradius(r)
    if isfinite(u)
        iszero(u) && return S.hi
        e = max(e,absbound(r-inv(_CB(u))))
    end
    return min(S.hi,(S^2*Ball(e)).hi)
end
function PadeTaylor.error_at(c::_PoleChart,z)
    r = reciprocal_enclosure(c,z)
    abs(r).lo>0 || return BigFloat(Inf)
    return absbound(inv(r)-_CB(inv(midpoint(r))))
end
function PadeTaylor.germ_at(eq::ODE{2},c::_PoleChart,z;sheet=c.sheet)
    boxes = enclose_state(c,z)
    return Germ(z,midpoint.(boxes);error=ballradius.(boxes),sheet)
end

function _pole_laurent(f,a,x,E)
    z = ball(x,E)
    if f isa _FirstPole
        return one(x),zero(x)
    elseif f isa _SimplePole
        L = midpoint(inv(first(f(z,(_CB(0),_CB(0))))))
        return L,L
    end
    _,p = enclose_state(a,z)
    v,h = f(z,(_CB(0),p))
    return midpoint(inv(v^2)),f.e isa Equation{3} ? zero(x) : midpoint(-h/v^3)
end

# Bound q′−d on the entire physical disc, including the derivative
# of the omitted series. A sufficient condition for global injectivity.
function _pole_region(a,r)
    ρ = Ball(r)/Ball(a.radius)
    coeffs = a.series[1]
    d = midpoint(coeffs[1]/Ball(a.radius))
    iszero(d) && return nothing
    n = length(coeffs)-1
    D = Ball(a.fieldbounds[1])*ρ^n/(1-ρ)
    for k in n:-1:2
        D += abs(k*coeffs[k]/Ball(a.radius))*ρ^(k-1)
    end
    K = (D+abs(coeffs[1]/Ball(a.radius)-_CB(d)))/abs(_CB(d))
    return coeffs[0],d,K
end
function _pole_features(f,a,r)
    Z = _CB(a.centre)
    region = _pole_region(a,r)
    isnothing(region) && return nothing
    q0,d,K = region
    K.hi < 1 || return nothing
    found = PadeTaylor.Feature[]
    abs(q0).lo > (abs(_CB(d))*(1+K)*r).hi && return found
    x = midpoint(Z)
    for _ in 1:10
        absbound(_CB(x)-Z)<r || return nothing
        q,p = enclose_state(a,x)
        E = (abs(q/_CB(d))/(1-K)).hi
        next = midpoint(_CB(x)-q/first(f(_CB(x),(q,p))))
        if (abs(_CB(x)-Z)+E).hi < r && (x==next || iszero(E) ||
                absbound(_CB(next)-_CB(x)) <= ballradius(q/_CB(d)))
            m = _multiplicity(f)
            lead,residue = _pole_laurent(f,a,x,E)
            push!(found,PadeTaylor.Feature(x,m,lead,residue,E,false,false,false,false,true))
            return found
        end
        x = next
    end
    return nothing
end

"""
    PoleDisc(; order=80, branch=:auto, radius=nothing)

Validated atlas maker for a neighbourhood of a movable pole. Use
`Atlas(ODE(e),g;maker=PoleDisc())` or `makechart(PoleDisc(),ODE(e),g)`.
The initial germ must bound both state errors. Every returned disc
has a certified pole count (zero or one in a single-pole chart).
For V and VI with α≠0, branch=:pair requires a pair of distinct
simple poles in one disc. Pass a physical read radius
to require that disc. Read `reciprocal_enclosure(chart,z)` even at poles.
"""
Base.@kwdef struct PoleDisc <: Maker
    order::Int = 80
    branch::Union{Int,Symbol} = :auto
    radius::Union{Real,Nothing} = nothing
end

function _proved_chart(m,f,c,y,g;tol,germ_tol,sheet)
    m.order>=2 || throw(DomainError(m.order))
    absbound(_CB(c)-_CB(Complex{BigFloat}(c)))==0 ||
        throw(ArgumentError("Use an exactly representable centre"))
    c = Complex{BigFloat}(c)
    r = isnothing(m.radius) ? nothing : BigFloat(m.radius)
    a = validated_taylor(System(f,length(y)),c,y;order=m.order,radius=isnothing(r) ? nothing : 4r)
    isnothing(r) && (r = a.radius/4)
    for _ in 1:32
        features = _pole_features(f,a,r)
        if !isnothing(features)
            model = _PoleModel(f,a,features)
            estimate = t->ballradius(reciprocal_enclosure(model,_CB(c)+_CB(t)*r))
            return Chart(Affine(c,r),model;domain=Disc(c,r),germ=g,sheet,provenance=(;maker=m),
                         profile=ErrorProfile(estimate;tol,germ_tol))
        end
        isnothing(m.radius) || break
        r /= 2
    end
    throw(PadeTaylor.KernelFailure("Cannot certify pole count at this radius"))
end

function _pole_inputs(g)
    errors = g.error isa Number ? (g.error,g.error) :
        g.error isa AbstractMatrix ? Tuple(sum(abs(_CB(x)) for x in row).hi for row in eachrow(g.error)) : g.error
    return map((x,r)->PadeTaylor.inflate(_CB(x),r),Tuple(g.state),Tuple(errors))
end
function _pole_lift(e,g,σ)
    f = _regular_field(e,σ,g.z)
    m = _multiplicity(f)
    u,v = _pole_inputs(g)
    q = m==1 ? inv(u) : σ*_ball_sqrt(inv(u))
    dq = -v*q^(m+1)/m
    F = first(f(_CB(g.z),(q,_CB(0))))
    return f,(q,(dq-F)/q^_resonance(f))
end

function _disc_equation(e::Equation{N,Direct}) where N
    E = Equation{N}(_CB.(parameters(e)))
    if N in (3,5,6)
        c = E.parameters[N==3 ? 3 : 1]
        iszero(c) || abs(c).lo>0 || throw(DomainError(e,"Unresolved order of pole"))
        N==3 && iszero(c) && abs(E.parameters[1]).lo==0 &&
            throw(DomainError(e,"Need α≠0 for a double pole of PIII"))
    end
    return E
end
function PadeTaylor.makechart(m::PoleDisc,eq::ODE{2},g::Germ;tol=1e-10,germ_tol=tol/100)
    e = _disc_equation(eq.rhs.f)
    if m.branch===:pair
        e isa Union{Equation{5},Equation{6}} && !iszero(parameters(e)[1]) ||
            throw(DomainError(e,"The opposite-residue pair requires V or VI with α≠0"))
        f = _PairPole(e)
        u,v = _pole_inputs(g)
        y = _pair_lift(f,_CB(g.z),u,v)
        return _proved_chart(m,f,g.z,y,g;tol,germ_tol,sheet=g.sheet)
    end
    m.branch in (:auto,1,-1) || throw(DomainError(m.branch))
    lifts = [_pole_lift(e,g,σ) for σ in (m.branch===:auto ? (1,-1) : (m.branch,))]
    f,y = argmin(pair->absbound(last(last(pair))),lifts)
    return _proved_chart(m,f,g.z,y,g;tol,germ_tol,sheet=g.sheet)
end

"""
    pole_disc(e,c,p; branch=1,order=80,radius=nothing)

Start at a prescribed pole c with free coordinate p. The sign branch
selects the reciprocal derivative for a simple pole. For the meaning
of p in each equation see pole_disc.md.
"""
function pole_disc(e,c,p;branch=1,order=80,radius=nothing)
    branch in (-1,1) || throw(DomainError(branch))
    f = _regular_field(_disc_equation(e),branch,c)
    f isa _DoublePole && _resonance(f)==0 && abs(_CB(p)).lo==0 &&
        throw(DomainError(p,"A double pole requires a nonzero inverse square root derivative"))
    return _proved_chart(PoleDisc(;order,branch,radius),f,c,(0,p),nothing;
                         tol=1e-10,germ_tol=1e-12,sheet=1)
end

"""Validated disc at a pole c of ℘(z−c;g₂,g₃)."""
function elliptic_disc(c,g₂,g₃;order=80,radius=nothing)
    f = _FirstPole(0,-_CB(g₂)/2)
    return _proved_chart(PoleDisc(;order,radius),f,c,(0,-_CB(g₃)/8),nothing;
                         tol=1e-10,germ_tol=1e-12,sheet=1)
end

# A single regular chart for a close pair of opposite PV or PVI residues.
struct _PairPole{E}
    e::E
end
_multiplicity(::_PairPole) = 1
function _pair_lift(f::_PairPole,z,u,w)
    L = f.e isa Equation{5} ? z : z*(z-1)
    q,v = inv(u),-w/u^2
    return q,v,(v^2-2parameters(f.e)[1]/L^2)/q
end
function (f::_PairPole{<:Equation{6}})(z,(q,v,H))
    α,β,γ,δ = parameters(f.e)
    L = z*(z-1)
    a,b = 1-q,1-z*q
    D = β*z+γ*(z-1)/a^2+δ*L/b^2
    B = H*(1/a+z/b)/2+α*(z+1/a+z^2/b)/L^2+v/b+a*b*D/L^2
    return v, H/2-(2z-1)*v/L-q*B, -2*(2z-1)*H/L-2v*B
end
function (f::_PairPole{<:Equation{5}})(z,(q,v,H))
    α,β,γ,δ = parameters(f.e)
    B = (H+α*(3-q)/z^2)/(1-q)+β*(1-q)^2/z^2+γ/z+δ*(1+q)/(1-q)
    return v, H/2-v/z-q*B, -2H/z-2v*B
end

function _pole_features(::_PairPole,a,r)
    P = a.series[1]
    ρ = Ball(r)/Ball(a.radius)
    B = abs(P[0])+ρ*abs(P[1])+tail_bound(a,ρ.hi)
    for k in 3:length(P)-1
        B += abs(P[k])*ρ^k
    end
    B.hi < (abs(P[2])*ρ^2).lo || return nothing
    c = a.centre
    h,l,m = midpoint(P[0]),midpoint(P[1]),midpoint(P[2])
    Δ = sqrt(l^2-4m*h)
    found = PadeTaylor.Feature[]
    for σ in (-1,1)
        x = c+a.radius*(-l+σ*Δ)/(2m)
        for _ in 1:10
            absbound(_CB(x)-_CB(c))<r || return nothing
            q,v,_ = enclose_state(a,x)
            abs(v).lo>0 || return nothing
            next = midpoint(_CB(x)-q/v)
            next==x && break
            x = next
        end
        absbound(_CB(x)-_CB(c))<r || return nothing
        q,v,_ = enclose_state(a,x)
        d = _CB(midpoint(v))
        abs(d).lo>0 || return nothing
        E = 2absbound(q/d)
        (abs(_CB(x)-_CB(c))+E).hi < r || return nothing
        K = (abs(v-d)+Ball(E)*a.fieldbounds[2])/abs(d)
        K.hi<1//2 || return nothing
        _,p,_ = enclose_state(a,ball(x,E))
        abs(p).lo>0 || return nothing
        L = midpoint(inv(p))
        push!(found,PadeTaylor.Feature(x,1,L,L,E,false,false,false,false,true))
    end
    p,q = found
    (Ball(p.error)+q.error).hi < abs(_CB(p.location)-_CB(q.location)).lo || return nothing
    return found
end
