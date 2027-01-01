export CriticalAtlas, critical_atlas

struct CriticalAtlas{C,A}
    chart::C
    bridge::A
    depth::Int
end

# ζ = log(t), f = (q−q₀)/(A exp(ρζ)). The exponentials do not
# enter via fractional powers, even when crossing several sheets.
function _bridge_equation(c)
    ρ,L = _ordinary(c.exponent),_ordinary(c.amplitude)
    α,β,γ,δ = _ordinary.(c.params)
    e = c.equation
    function force(z,f,v)
        t = exp(z)
        x = L*exp(ρ*z)*f
        y = t/x
        w = ρ+v/f
        if e isa Equation{3}
            G = α*t*x+β*y+γ*(t*x)^2+δ*y^2
        elseif e isa Equation{5}
            q = 1+x
            G = x*w^2/(2q)+x*(α*q+β/q)+γ*y*q+δ*y^2*q*(q+1)
        else
            J = α*x+β*y+γ*x*(t-1)/(x-1)^2+δ*y*(t-1)/(1-y)^2
            G = (y/(1-y)+x/(x-1))*w^2/2+(t/(1-t)-y/(1-y))*w+
                (x-1)*(1-y)*J/(1-t)^2
        end
        return v^2/f+f*G
    end
    return ODE(force;order=2)
end

# Check a whole angular strip, out to the switch circle, against
# the power chart majorant. Both bounds decrease farther in.
function _bridge_depth(c,h)
    ρ,A = c.exponent,c.amplitude
    R = parent(real(ρ))
    μ = R(min(BigFloat(real(_xpower(c)),RoundDown),BigFloat(real(1-ρ),RoundDown)))
    μ > 0 || throw(DomainError(ρ))
    b = abs(imag(ρ))*R(h)
    D = max(1,ceil(Int,BigFloat((9+b+abs(log(abs(A))))/μ)))
    for _ in 1:32
        x = abs(A)*exp(b-D*real(_xpower(c)))
        y = exp(b-D*real(1-ρ))/abs(A)
        !isnothing(_majorant(c,x,y,μ,4096)) && return D
        D += cld(D,8)
    end
    throw(DomainError(ρ,"Could not enclose the whole switch circle"))
end

"""
    critical_atlas(c::CriticalChart; radius=1/2, halfwidth=π, ...)

Extend the power chart outwards with a Padé atlas in log t. Cover
0 < |t| ≤ radius, |arg t + 2π turns| ≤ halfwidth, including poles.
Use the local variables of the power chart. The bridge has the
usual estimated atlas error, the inner power chart its proved tail.
"""
function critical_atlas(c::CriticalChart;radius=1//2,halfwidth=big(π),tol=big"1e-36",
        germ_tol=tol*big"1e-12",kernel=PadeKernel(34,34),maxcharts=10000)
    radius > 0 && halfwidth > 0 || throw(DomainError((radius,halfwidth)))
    h = BigFloat(halfwidth)
    D = _bridge_depth(c,h)
    K = parent(c.exponent)
    t = exp(K(-D))
    g = critical_state(c,t)
    a = c.amplitude*exp(-D*c.exponent)
    seed = _enclosed_germ(-D,(;value=g.offset/a,derivative=(g.scaled_derivative-c.exponent*g.offset)/a))
    A = Atlas(_bridge_equation(c),seed;tol,germ_tol,kernel,scale=one(BigFloat))
    box = Box(-BigFloat(D),max(log(BigFloat(radius)),BigFloat(1-D)),-h,h)
    r = cover!(A,box;maxcharts)
    iscovered(r) || error("Critical chart extension stalled at $(length(A)) charts: $r")
    return CriticalAtlas(c,A,D)
end

function _bridge_point(B,t,turns)
    iszero(t) && throw(DomainError(t,"Fixed singularity"))
    z = log(Complex{BigFloat}(t))+2turns*big(π)*im
    return z,real(z) <= -B.depth
end

# Push a chordal disc through the affine map f ↦ a f + b. Include
# the rounding of its homogeneous representative. See bridge.md.
function _affine_read((p0,q0),err,a,b)
    K = parent(a)
    p,q = K(p0),K(q0)
    P = a*p+b*q
    u,v = _ordinary(P),_ordinary(q)
    ε = parent(real(a))(err)
    ε < 1 || return (u,v),one(BigFloat)
    R = sqrt(abs(P)^2+abs(q)^2)
    S = sqrt(abs(b*conj(p)-a*conj(q))^2+abs(p)^2)
    d = R*sqrt(1-ε^2)-ε*S
    d>0 || return (u,v),one(BigFloat)
    roundoff = abs(P*K(v)-q*K(u))/(R*sqrt(abs(K(u))^2+abs(K(v))^2))
    E = abs(a)*ε*(abs(p)^2+abs(q)^2)/(R*d)+roundoff
    return (u,v),min(one(BigFloat),BigFloat(E,RoundUp))
end

function _critical_read(B::CriticalAtlas,t,turns,a=1,b=0)
    c = B.chart
    K = parent(c.exponent)
    z,inner = _bridge_point(B,t,turns)
    if inner
        y = K(a)*critical_state(c,t;turns).value+K(b)
        u = _ordinary(y)
        return (u,one(u)),BigFloat(abs(y-K(u)),RoundUp)
    end
    x = c.amplitude*exp(c.exponent*K(z))
    s = c.equation isa Equation{5} ? 1 : 0
    return _affine_read(homogeneous(B.bridge,z),chordal_error_at(B.bridge,z),K(a)*x,K(b)+s*K(a))
end

PadeTaylor.homogeneous(B::CriticalAtlas,t::Number;turns::Integer=0) = first(_critical_read(B,t,turns))
PadeTaylor.chordal_error_at(B::CriticalAtlas,t::Number;turns::Integer=0) = last(_critical_read(B,t,turns))
(B::CriticalAtlas)(t::Number;kwargs...) = /(homogeneous(B,t;kwargs...)...)

function _germ_boxes(K,g)
    L = PadeTaylor._error_factor(g.error,2)
    R = parent(real(K(0)))
    return ntuple(2) do j
        δ = sum(i -> abs(K(_ordinary(L[j,i]))),axes(L,2);init=R(0))
        _widen(K(_ordinary(g.state[j])),δ)
    end
end

function PadeTaylor.germ_at(B::CriticalAtlas,t::Number;turns::Integer=0)
    t = Complex{BigFloat}(t)
    c = B.chart
    z,inner = _bridge_point(B,t,turns)
    inner && return germ_at(c,t;turns)
    K = parent(c.exponent)
    g = germ_at(B.bridge,z)
    f,v = _germ_boxes(K,g)
    x = c.amplitude*exp(c.exponent*K(z))
    s = c.equation isa Equation{5} ? 1 : 0
    return _enclosed_germ(t,(;value=x*f+s,derivative=x*(c.exponent*f+v)/K(t)))
end
