# A posteriori discs for regular and pole coordinates. See certified.md.
# A trajectory is a candidate polynomial, with no accuracy assumption.
# Evaluate the field simultaneously as a rational function on that
# trajectory and as a first derivative on an enclosing tube.
export CertifiedContinuation

const _AP = Nemo.AcbPolyRingElem
const _AR = Nemo.ArbFieldElem

struct _Expression
    p::_AP
    q::_AP
    range::_AC
    grad::NTuple{2,_AC}
end
function _to_acb(K,v::_CB)
    z = midpoint(v)
    return _widen(K(z),parent(real(K(0)))(ballradius(v)))
end
_to_acb(K,v) = K(v)
function _constant(a::_Expression,b)
    y = _to_acb(parent(a.range),b)
    return _Expression(parent(a.p)(y),one(a.q),y,(zero(y),zero(y)))
end
Base.:-(a::_Expression) = _Expression(-a.p,a.q,-a.range,map(-,a.grad))
function Base.:+(a::_Expression,b::_Expression)
    p = a.p*b.q+b.p*a.q
    return _Expression(p,a.q*b.q,a.range+b.range,a.grad .+ b.grad)
end
Base.:-(a::_Expression,b::_Expression) = a+(-b)
function Base.:*(a::_Expression,b::_Expression)
    d = a.range .* b.grad .+ b.range .* a.grad
    return _Expression(a.p*b.p,a.q*b.q,a.range*b.range,d)
end
function Base.inv(a::_Expression)
    v = inv(a.range)
    return _Expression(a.q,a.p,v,(-v^2) .* a.grad)
end
Base.:/(a::_Expression,b::_Expression) = a*inv(b)
function Base.:^(a::_Expression,n::Integer)
    n>0 || throw(ArgumentError("Only positive powers occur in the field"))
    return _Expression(a.p^n,a.q^n,a.range^n,(n*a.range^(n-1)) .* a.grad)
end
for op in (:+,:-,:*,:/)
    @eval begin
        Base.$op(a::_Expression,b::Number) = $op(a,_constant(a,b))
        Base.$op(b::Number,a::_Expression) = $op(_constant(a,b),a)
    end
end

# Coefficient majorant on |z−centre| ≤ r. All radii are in physical units.
function _variation(P,r,lo=1)
    s = zero(r)
    for k in Nemo.degree(P):-1:lo
        s = r*s+abs(Nemo.coeff(P,k))
    end
    return s*r^lo
end

struct _Tube <: PadeTaylor.ValidatedApproximation
    centre::Complex{BigFloat}
    radius::BigFloat
    path::NTuple{2,_AP}
    error::NTuple{2,_AR}
    velocity::_AC
end

function PadeTaylor.enclose_state(a::_Tube,z)
    absbound(_CB(z)-_CB(a.centre))<=a.radius || throw(DomainError(z,"Outside the certified tube"))
    K = parent(a.velocity)
    d = _to_acb(K,z)-K(a.centre)
    return map(a.path,a.error) do P,e
        _to_box(_widen(Nemo.evaluate(P,d),e))
    end
end
PadeTaylor.enclosure(a::_Tube,z) = first(enclose_state(a,z))
PadeTaylor.singularities(::_Tube) = PadeTaylor.Feature[]
(a::_Tube)(z) = midpoint(enclosure(a,z))
const _RegularDisc = Chart{<:Affine,<:_Tube}
PadeTaylor.enclosure(c::_RegularDisc,z) = enclosure(c.approximant,z)
PadeTaylor.enclose_state(c::_RegularDisc,z) = enclose_state(c.approximant,z)
function PadeTaylor.germ_at(eq::ODE{2},c::_RegularDisc,z;sheet=c.sheet)
    boxes = enclose_state(c,z)
    return Germ(z,midpoint.(boxes);error=ballradius.(boxes),sheet)
end
PadeTaylor.error_at(c::_RegularDisc,z) = ballradius(enclosure(c,z))
PadeTaylor.chordal_error_at(c::_RegularDisc,z,s=1) = error_at(c,z)
PadeTaylor.value_scale(::_RegularDisc) = 1
PadeTaylor.derivatives(c::Union{_RegularDisc,_PoleChart},z,::Val{2}) = midpoint.(enclose_state(c,z))

function _pole_region(a::_Tube,r)
    q0 = enclosure(a,a.centre)
    d = _ordinary(Nemo.coeff(a.path[1],1))
    iszero(d) && return nothing
    K = abs(_to_box(a.velocity)-_CB(d))/abs(_CB(d))
    return q0,d,K
end

function _tube_features(field,a,r)
    # When q turns around away from zero there is no need to prove
    # injectivity. Requiring it there can shrink a whole chain of discs
    # to the stationary point. The path and its uniform error suffice.
    P = a.path[1]
    R = parent(a.error[1])
    if abs(Nemo.coeff(P,0)) > _variation(P,R(r))+a.error[1]
        return PadeTaylor.Feature[]
    end
    return _pole_features(field,a,r)
end

function _validate_path(field,z,y,path,R,b)
    K = parent(Nemo.coeff(path[1],0))
    k = parent(real(K(0)))
    r = k(R)
    o,f = zero(K),one(K)
    variable(P,g,δ) = _Expression(P,one(P),_widen(Nemo.coeff(P,0),_variation(P,r)+δ),g)
    t = variable(Nemo.gen(parent(path[1]))+K(z),(o,o),zero(b))
    X = variable(path[1],(f,o),b)
    Y = variable(path[2],(o,f),b)
    F = field(t,(X,Y))
    all(g->isfinite(g.range) && all(isfinite,g.grad),F) || return nothing
    # Weighted infinity norm, approximately balancing the off-diagonal terms.
    a,c = abs(F[1].grad[2]),abs(F[2].grad[1])
    w = k(clamp(sqrt((1+BigFloat(c,RoundUp))/(1+BigFloat(a,RoundUp))),big"0.0001",big"10000"))
    weights = (one(w),w)
    L,E = zero(w),zero(w)
    for i in 1:2
        g,P = F[i],path[i]
        l = (abs(g.grad[1])+abs(g.grad[2])*w)/weights[i]
        L = k(max(BigFloat(L,RoundUp),BigFloat(l,RoundUp)))
        L*r<3 || return nothing
        low = abs(Nemo.coeff(g.q,0))-_variation(g.q,r)
        low>0 || return nothing
        residual = Nemo.derivative(P)*g.q-g.p
        defect = _variation(residual,r,0)/low
        seed = abs(Nemo.coeff(P,0)-_to_acb(K,y[i]))
        E = k(max(BigFloat(E,RoundUp),BigFloat((seed+r*defect)/weights[i],RoundUp)))
    end
    err = (E*exp(L*r)) .* weights
    all(e->e<b,err) || return nothing
    return _Tube(z,R,path,err,F[1].range)
end

"""
    CertifiedContinuation(; order=80, digits, radius=1)

Atlas maker for direct Painlevé I–VI. Propagate a ball germ with a
polynomial defect bound, switching to regular coordinates near poles.
`digits` sets the target local accuracy used to propose a radius.
`radius` is an upper limit in the physical coordinate. Use BigFloat
germs, increasing precision and order on long or unstable paths.
The proof starts at the input germ and assumes its errors are bounds.
"""
Base.@kwdef struct CertifiedContinuation <: Maker
    order::Int = 80
    digits::Int = floor(Int,precision(BigFloat)*0.20)
    radius::Real = 1
end

function _trajectory(m,problem,z,y)
    mid = midpoint.(y)
    jet = PadeTaylor.jet(problem,z,mid,one(BigFloat),m.order)
    polys = if problem isa ODE
        (jet,PadeTaylor.derivative(jet))
    else
        Tuple(jet)
    end
    K = Nemo.AcbField(precision(BigFloat))
    ring,_ = Nemo.polynomial_ring(K,"s";cached=false)
    return map(a->ring(K.(a.coefficients)),polys)
end

function _tube_radius(m,path)
    r = BigFloat(m.radius)
    for a in path
        n = Nemo.degree(a)
        for k in n:-1:max(1,m.order-7)
            d = abs(Nemo.coeff(a,k))
            iszero(d) && continue
            r = min(r,exp((-m.digits*log(big(10.0))-log(BigFloat(d,RoundUp)))/k))
        end
    end
    return r
end

struct _LiftRegion{D,P}
    disc::D
    features::P
end
PadeTaylor._germ_disc(d::_LiftRegion) = d.disc
PadeTaylor._clearance(d::_LiftRegion,z) = minimum(p->abs(p.location-z),d.features;init=BigFloat(Inf))
Base.in(z::Number,d::_LiftRegion) = z in d.disc && all(p->abs(p.location-z)>2p.error,d.features)

function _tube_chart(m,problem,field,z,y,g,tol,germ_tol,pole)
    path = _trajectory(m,problem,z,y)
    r = _tube_radius(m,path)
    b = parent(real(Nemo.coeff(path[1],0)))(1//10^8)
    for _ in 1:24
        isfinite(r) && r>0 || break
        a = _validate_path(field,z,y,path,r,b)
        if !isnothing(a)
            radius = r*(1-big"1e-10")
            ps = pole ? _tube_features(field,a,radius) : ()
            if !isnothing(ps)
                model = pole ? _PoleModel(field,a,ps) : a
                profile = ErrorProfile(BigFloat(a.error[1],RoundUp);tol,germ_tol)
                domain = Disc(z,radius)
                germ_domain = pole ? _LiftRegion(domain,ps) : domain
                return Chart(Affine(z,radius),model;domain,germ_domain,germ=g,
                    provenance=(;maker=m),profile)
            end
        end
        r *= 3//4
    end
    throw(PadeTaylor.KernelFailure("Unable to validate this trajectory"))
end

struct _OrdinaryField{F}
    f::F
end
(a::_OrdinaryField)(z,(u,v)) = (v,a.f(z,u,v))
function _continuation_equation(eq)
    f = eq.rhs.f
    return f isa Equation{1,Reflected} ? nothing : f
end
_nominal(f::_FirstPole,e) = f
_nominal(f::_SimplePole,e) = _SimplePole(e,f.A isa _CB ? midpoint(f.A) : f.A)
function PadeTaylor.makechart(m::CertifiedContinuation,eq::ODE{2},g::Germ;tol=1e-10,germ_tol=tol/100)
    z = Complex{BigFloat}(g.z)
    absbound(_CB(g.z)-_CB(z))==0 || throw(ArgumentError("Use an exactly representable germ centre"))
    u,v = _pole_inputs(g)
    e = _continuation_equation(eq)
    if abs(u).lo>1 && (isnothing(e) || e isa Union{Equation{1},Equation{2},_AffineSector} || abs(u).lo>4)
        if isnothing(e)
            lifts = map((1,-1)) do σ
                f = _FirstPole(-1,0)
                q = σ*_ball_sqrt(inv(u))
                dq = -v*q^3/2
                return f,(q,(dq-first(f(_CB(z),(q,_CB(0)))))/q^6)
            end
        else
            lifts = map(σ->_pole_lift(_disc_equation(e),g,σ),(1,-1))
        end
        f,y = argmin(p->absbound(last(last(p))),lifts)
        if f isa Union{_FirstPole,_SimplePole}
            A = first(f(_CB(z),(_CB(0),_CB(0))))
            if absbound(first(f(_CB(z),y))-A)<0.6abs(A).lo
                nominal = _nominal(f,e)
                return _tube_chart(m,System(nominal,2),f,z,y,g,tol,germ_tol,true)
            end
        else
            return makechart(PoleDisc(;order=m.order),eq,g;tol,germ_tol)
        end
    end
    rhs = isnothing(e) ? (z,u,v)->6u^2-z : _disc_equation(e)
    return _tube_chart(m,eq,_OrdinaryField(rhs),z,(u,v),g,tol,germ_tol,false)
end

# Avoid the ill-conditioned detour through a large physical value and
# derivative if both sides of an overlap use the same pole coordinates.
function PadeTaylor._child(m::CertifiedContinuation,A,g,i,ws)
    a = A[i].approximant
    t,h = A.tol*A.scale,A.germ_tol*A.scale
    if a isa _PoleModel && a.solution isa _Tube
        f = a.field
        y = enclose_state(a.solution,g.z)
        if absbound(y[1]) < 1
            nominal = _nominal(f,_continuation_equation(A.problem))
            return _tube_chart(m,System(nominal,2),f,Complex{BigFloat}(g.z),y,g,t,h,true)
        end
    end
    return makechart(m,A.problem,g;tol=t,germ_tol=h)
end

export certified_discrepancy
"""
    certified_discrepancy(A, proof, z; scale=A.scale)

At z, an enclosure of the discrepancy in the chordal metric between
the scalar read of A and the solution in the certified atlas. Also
returns the reported error and the interval for their ratio. At an
infinite scalar read compare the homogeneous pair directly. The two
atlases must represent the same branch.
"""
function certified_discrepancy(A::Atlas,proof::Atlas,z;scale=A.scale)
    c = proof[owner(proof,z)]
    exact = c isa _PoleChart ? (one(_CB),reciprocal_enclosure(c,z)) :
        (enclosure(c,z),one(_CB))
    u = A(z)
    seen = isfinite(u) ? (_CB(u),one(_CB)) : _CB.(homogeneous(A,z))
    error = chordal(seen,exact,Ball{BigFloat}(scale))
    stated = chordal_error_at(A,z,scale)
    return (;z,error,stated,ratio=error/Ball{BigFloat}(stated))
end

"""
    certified_discrepancy(pole, reference)

Bound the positional error of a pole relative to a certified feature
of the same multiplicity. Identify the corresponding pole first.
"""
function certified_discrepancy(p::PadeTaylor.Feature,q::PadeTaylor.Feature)
    p.multiplicity==q.multiplicity || throw(DomainError(p,"Pole orders disagree"))
    d = abs(_CB(p.location)-_CB(q.location))
    r = Ball{BigFloat}(q.error)
    error = Ball(max(zero(r.lo),(d-r).lo),(d+r).hi)
    return (;z=p.location,error,stated=p.error,ratio=error/Ball{BigFloat}(p.error))
end

certified_discrepancy(u::Transcendent,proof::Atlas,z;kwargs...) = certified_discrepancy(atlas(u),proof,z;kwargs...)
