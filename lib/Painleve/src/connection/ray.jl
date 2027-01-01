export ConnectionRay, connection_ray

struct ConnectionRay{E,S,W}
    equation::E
    surface::S
    waves::W
    frequency::_AC
    contact::BigFloat
    order::Int
end

"""
    connection_ray(e,data; contact=256, branch=0, bits=256, order=36)

Connect a generic power at zero to the two-wave regime at infinity
on the positive axis of PIII or PV. Supply the positive-real marked
`monodromy_data`. The PIII equilibrium is selected by `branch`.
The physical contact point is z=contact, with positive real wave
frequency. The result is callable on positive z, subject to the
wave residual test. See ray.md for the conditional error and domain.
"""
function connection_ray(e::Union{Equation{3},Equation{5}},data;contact=256,branch=0,
        bits=256,order=36,tol=big"1e-36",wave_tol=big"1e-33",kernel=PadeKernel(34,34))
    K = Nemo.AcbField(bits)
    ω = e isa Equation{3} ? _piii_parameters(e,K,branch)[2] : sqrt(-K(parameters(e)[4])/2)
    iszero(imag(ω)) && real(ω)>0 && contact>1 ||
        throw(DomainError((ω,contact),"Need ω>0 and contact>1"))
    c = monodromy_chart(e,data;bits)
    opts = (;tol,kernel,germ_tol=tol*big"1e-10")
    B = critical_atlas(c;radius=1,opts...)
    first = germ_at(B,1)
    # The log-coordinate and physical derivatives coincide at z=1.
    seed = Germ(complex(zero(BigFloat)),first.state;error=first.error)
    A = Atlas(ODE(incoordinate(e,Exponential())),seed;scale=one(BigFloat),opts...)
    x = BigFloat(contact)
    r = cover!(A,Segment(0,log(x));tasks=1)
    iscovered(r) || error("Wave contact stalled at $(length(A)) charts: $r")
    S = ConnectedSurface(A,B,one(x),big(π))
    g = germ_at(S,x)
    w = e isa Equation{3} ? piii_waves(e,g;branch,order,bits,tol=wave_tol) :
                           pv_waves(e,g;order,bits,tol=wave_tol)
    return ConnectionRay(e,S,w,ω,x,order)
end

function _ray_wave(R,z)
    t = real(R.frequency)*z
    f = R.equation isa Equation{3} ? piii_wave_state : pv_wave_state
    return f(R.equation,t,R.waves;order=R.order,bits=precision(parent(R.frequency)))
end

function _ray_read(R,z)
    z>0 || throw(DomainError(z,"Use a positive real point"))
    z<=R.contact && return _joined_read(R.surface,z)
    y = _ray_wave(R,z).value
    q = _ordinary(y)
    return (q,one(q)),min(one(BigFloat),BigFloat(abs(y-parent(y)(q)),RoundUp))
end
PadeTaylor.homogeneous(R::ConnectionRay,z::Real) = first(_ray_read(R,z))
PadeTaylor.chordal_error_at(R::ConnectionRay,z::Real) = last(_ray_read(R,z))
(R::ConnectionRay)(z::Real) = /(homogeneous(R,z)...)
function PadeTaylor.germ_at(R::ConnectionRay,z::Real)
    z>0 || throw(DomainError(z,"Use a positive real point"))
    z<=R.contact && return germ_at(R.surface,z)
    x = BigFloat(z)
    return _enclosed_germ(x,_ray_wave(R,x))
end

piii_waves(e::Equation{3},data::NamedTuple;kwargs...) = connection_ray(e,data;kwargs...).waves
pv_waves(e::Equation{5},data::NamedTuple;kwargs...) = connection_ray(e,data;kwargs...).waves
