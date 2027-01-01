export ConnectionRay, connection_ray

struct ConnectionRay{E,S,W,F}
    equation::E
    surface::S
    waves::W
    frequency::_AC
    direction::Complex{BigFloat}
    turns::Int
    contact::BigFloat
    expansion::F
end

"""
    connection_ray(e,data; contact=256, branch=0, orientation=1, turns=0, ...)

Connect a generic power at zero to the two-wave regime at infinity
along an oscillatory ray of PIII or PV. Supply the positive-real marked
`monodromy_data`. The PIII equilibrium is selected by `branch`.
The sign of the frequency is
selected by `orientation=±1`. The result R is callable at positive
distances r, meaning physical z = r R.direction on the given lift.
The contact distance is radial. For positive real frequency the
argument is the ordinary physical coordinate. See ray.md for the conditional error and domain.
"""
function connection_ray(e::Union{Equation{3},Equation{5}},data;contact=256,branch=0,orientation=1,turns::Integer=0,
        bits=256,order=36,tol=big"1e-36",wave_tol=big"1e-33",kernel=PadeKernel(34,34))
    K = Nemo.AcbField(bits)
    orientation in (-1,1) || throw(DomainError(orientation))
    ω = e isa Equation{3} ? _piii_parameters(e,K,branch,orientation)[2] :
                           orientation*sqrt(-K(parameters(e)[4])/2)
    !Nemo.contains_zero(ω) && contact>1 ||
        throw(DomainError((ω,contact),"Need ω≠0 and contact>1"))
    direction = iszero(imag(ω)) ? complex(BigFloat(real(ω)>0 ? 1 : -1)) : _ordinary(abs(ω)/ω)
    lift(z) = log(z)+2turns*big(π)*im
    start = lift(direction)
    h = max(big(π),abs(imag(start)))
    c = monodromy_chart(e,data;bits)
    opts = (;tol,kernel,germ_tol=tol*big"1e-10")
    B = critical_atlas(c;radius=max(one(BigFloat),abs(direction)),halfwidth=h,opts...)
    first = germ_at(B,direction;turns)
    q,v = _germ_boxes(K,first)
    seed = _enclosed_germ(start,(;value=q,derivative=K(direction)*v))
    A = Atlas(ODE(incoordinate(e,Exponential())),seed;scale=one(BigFloat),opts...)
    x = BigFloat(contact)
    r = cover!(A,Segment(start,lift(x*direction));tasks=1)
    iscovered(r) || error("Wave contact stalled at $(length(A)) charts: $r")
    S = ConnectedSurface(A,B,abs(direction),h)
    g = germ_at(S,x*direction;turns)
    w = e isa Equation{3} ? piii_waves(e,g;branch,orientation,order,bits,tol=wave_tol) :
                           pv_waves(e,g;orientation,order,bits,tol=wave_tol)
    expansion = _prepare_irregular(e,w.plus,w.minus,order,branch,orientation)
    return ConnectionRay(e,S,w,ω,direction,turns,x,expansion)
end

function _ray_wave(R,z)
    t = R.frequency*(BigFloat(z)*R.direction)
    return _irregular_state(R.expansion,t)
end

function _ray_read(R,z)
    z>0 || throw(DomainError(z,"Use a positive real point"))
    z<=R.contact && return _joined_read(R.surface,BigFloat(z)*R.direction;turns=R.turns)
    y = _ray_wave(R,z).value
    q = _ordinary(y)
    return (q,one(q)),min(one(BigFloat),BigFloat(abs(y-parent(y)(q)),RoundUp))
end
PadeTaylor.homogeneous(R::ConnectionRay,z::Real) = first(_ray_read(R,z))
PadeTaylor.chordal_error_at(R::ConnectionRay,z::Real) = last(_ray_read(R,z))
(R::ConnectionRay)(z::Real) = /(homogeneous(R,z)...)
function PadeTaylor.germ_at(R::ConnectionRay,z::Real)
    z>0 || throw(DomainError(z,"Use a positive real point"))
    z<=R.contact && return germ_at(R.surface,BigFloat(z)*R.direction;turns=R.turns)
    x = BigFloat(z)
    return _enclosed_germ(x*R.direction,_ray_wave(R,x))
end

piii_waves(e::Equation{3},data::NamedTuple;kwargs...) = connection_ray(e,data;kwargs...).waves
pv_waves(e::Equation{5},data::NamedTuple;kwargs...) = connection_ray(e,data;kwargs...).waves
