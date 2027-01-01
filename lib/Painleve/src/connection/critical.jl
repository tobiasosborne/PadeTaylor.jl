# The recurrence and sufficient domain of this chart are in critical.md.
export CriticalChart, critical_state

struct CriticalChart{E}
    equation::E
    exponent::_AC
    amplitude::_AC
    params::NTuple{4,_AC}
end

"""
    CriticalChart(e, ρ, A; bits=256)

Chart at zero of PIII or PVI with q ∼ A t^ρ, or PV with q−1 ∼ A t^ρ.
For real exponents use −1 < ρ < 1 for III and 0 < ρ < 1 for V
and VI. Nonreal exponents also allow oblique approaches on the log
cover. Call `critical_state(chart,t;turns=0)` for the
value and derivative on any lift meeting the proved tail condition.
"""
function CriticalChart(e::Union{Equation{3},Equation{5},Equation{6}},ρ,A;bits=256)
    coordinate(e) isa Direct || throw(ArgumentError("Use direct coordinates"))
    K = Nemo.AcbField(bits)
    c = CriticalChart(e,K(ρ),K(A),K.(parameters(e)))
    !Nemo.contains_zero(c.amplitude) || throw(DomainError(A,"Need A≠0"))
    _critical_gap(c)
    return c
end

_xpower(c) = c.equation isa Equation{3} ? 1+c.exponent : c.exponent

# Bound every homological denominator by projection on a single
# separating direction. The bisector works also for purely imaginary
# exponents, where radial projection would give zero.
function _critical_gap(c)
    p,q = _xpower(c),1-c.exponent
    R = parent(real(p))
    lower(x,y) = R(min(BigFloat(real(x),RoundDown),BigFloat(real(y),RoundDown)))
    μ = lower(p,q)
    μ>0 && return μ
    Nemo.contains_zero(p*q) && throw(DomainError(c.exponent,"A power exponent vanishes"))
    a = conj(p/abs(p)+q/abs(q))
    a /= abs(a)
    ν = lower(a*p,a*q)
    isfinite(ν) && ν>0 || throw(DomainError(c.exponent,"No common positive projection"))
    return ν
end

function _majorant(c,x,y,μ,s)
    e = c.equation
    a,b = (exp(one(μ))*s) .* (abs(x),abs(y))
    t = s^2*abs(x*y)
    w = abs(c.exponent)+μ
    α,β,γ,δ = abs.(c.params)
    if e isa Equation{3}
        B = α*a+β*b+γ*a^2+δ*b^2
    elseif e isa Equation{5}
        a < 1 || return nothing
        B = a*w^2/(2*(1-a))+a*(α*(1+a)+β/(1-a))+γ*b*(1+a)+δ*b^2*(1+a)*(2+a)
    else
        a < 1 && b < 1 && t < 1 || return nothing
        B = (a/(1-a)+b/(1-b))*w^2/2+(t/(1-t)+b/(1-b))*w +
            (1+a)*(1+b)/(1-t)^2*(α*a+β*b+γ*a*(1+t)/(1-a)^2+δ*b*(1+t)/(1-b)^2)
    end
    return B < μ^2/4 ? a : nothing
end

# Kronecker substitution x^i y^j -> Z^((N+1)(i+j)+i). No carry is
# possible in any retained coefficient. Store the values of the
# monomials with the coefficients, including the two sheet factors.
function _critical_series(c,x,y,order)
    e,ρ = c.equation,c.exponent
    r = _xpower(c)
    K = parent(x)
    ring,Z = Nemo.polynomial_ring(K,"Z";cached=false)
    stride = order+1
    X,Y,V = x*Z^(stride+1),y*Z^stride,zero(ring)
    T = x*y*Z^(2stride+1)
    Q,R,S = one(ring),one(ring),one(ring)
    α,β,γ,δ = c.params
    for n in 1:order
        lo = stride*n
        trunc(p) = Nemo.truncate(p,lo+stride)
        term(p,i) = Nemo.coeff(p,lo+i)
        if n>1
            Xv,Yv = X*V,Y*V
            for i in 1:n
                Nemo.setcoeff!(X,lo+i,term(Xv,i)/((i-1)*r+(n-i)*(1-ρ)))
            end
            for i in 0:n-1
                Nemo.setcoeff!(Y,lo+i,-term(Yv,i)/(i*r+(n-i-1)*(1-ρ)))
            end
        end
        w = ρ+V
        if e isa Equation{3}
            G = α*X+β*Y+γ*X^2+δ*Y^2
        elseif e isa Equation{5}
            Q = 1-trunc(X*Q)
            q = 1+X
            G = X*Q*w^2*K(1//2)+X*(α*q+β*Q)+γ*Y*q+δ*Y^2*q*(q+1)
        else
            Q,R,S = 1+trunc(X*Q),1+trunc(Y*R),1+trunc(T*S)
            J = α*X+β*Y+γ*X*trunc((T-1)*Q^2)+δ*Y*trunc((T-1)*R^2)
            G = trunc(Y*R-X*Q)*w^2*K(1//2)+trunc(T*S-Y*R)*w+
                trunc((X-1)*(1-Y)*S^2)*trunc(J)
        end
        for i in 0:n
            Nemo.setcoeff!(V,lo+i,term(G,i)/(i*r+(n-i)*(1-ρ)))
        end
    end
    return Nemo.evaluate(X,one(x)), Nemo.evaluate(V,one(x))
end

"""
    critical_state(chart, t; turns=0, order=nothing)

Return the enclosed `value`, `derivative` and `scaled_derivative` (tq′)
and the scale and order of the tail test. The lift adds 2πi times
`turns` to the principal logarithm. Decrease |t| if no scale works.
"""
function critical_state(c::CriticalChart,t;turns::Integer=0,order=nothing)
    ρ = c.exponent
    K = parent(ρ)
    z = K(t)
    x = c.amplitude*exp(ρ*(log(z)+2turns*K(im)*_pi(z)))
    y = z/x
    c.equation isa Equation{3} && (x *= z)
    μ = _critical_gap(c)
    s = 2
    a = _majorant(c,x,y,μ,s)
    isnothing(a) && throw(DomainError(t,"Outside the sufficient bidisc. Use a smaller |t|"))
    while s < 2^24
        trial = _majorant(c,x,y,μ,2s)
        isnothing(trial) && break
        s,a = 2s,trial
    end
    n = isnothing(order) ? max(2,cld(precision(K),trailing_zeros(s))) : order
    n > 0 || throw(DomainError(n))
    X,V = _critical_series(c,x,y,n)
    factor = parent(μ)(s)^(-n-1)
    X = _widen(X,a*factor)
    c.equation isa Equation{3} && (X /= z)
    w = ρ+_widen(V,μ*factor/4)
    q = c.equation isa Equation{5} ? 1+X : X
    return (;value=q,derivative=X*w/z,scaled_derivative=X*w,offset=X,scale=s,order=n)
end

(c::CriticalChart)(t;kwargs...) = critical_state(c,t;kwargs...).value

export mccoy_tracy_wu

"""
    mccoy_tracy_wu(λ; bits=256)

From ψ ∼ 2λ K₀(t) at +∞ for radial sinh-Gordon to the convergent
small-t chart of q=exp(−ψ) for PIII(0,0,1/4,−1/4). Requires 0<πλ<1.
See equations (1.5–8) of https://arxiv.org/abs/1710.04295.
"""
function mccoy_tracy_wu(λ;bits=256)
    R = Nemo.ArbField(bits)
    p = Nemo.const_pi(R)
    b = p*R(λ)
    0 < b < 1 || throw(DomainError(λ,"Need 0 < πλ < 1"))
    σ = 2asin(b)/p
    A = exp(-3σ*log(R(2)))*Nemo.gamma((1-σ)/2)/Nemo.gamma((1+σ)/2)
    return CriticalChart(PIII(0,0,1//4,-1//4),σ,A;bits)
end

# Convert Arb enclosures to an atlas germ. Include the conversion itself
# even when the caller uses fewer BigFloat bits than the source.
function _enclosed_germ(z,result)
    t = Complex{BigFloat}(z)
    K = Nemo.AcbField(precision(BigFloat))
    boxes = K(result.value),K(result.derivative)
    state = _ordinary.(boxes)
    err = maximum(BigFloat(abs(b-K(x)),RoundUp) for (b,x) in zip(boxes,state))
    isfinite(err) || throw(DomainError(z,"Unresolved critical germ"))
    return Germ(t,state;error=err)
end

"""
    germ_at(chart::CriticalChart, t; turns=0, order=nothing, from=nothing)

Read a germ in the chart's local coordinate, with the larger of the
two absolute state enclosures as its inherited error. Supply an integer
`from` to continue from a different winding on the log cover by
`critical_angular_state`. Seed an atlas with
`Atlas(ODE(chart.equation),germ_at(chart,t); ...)`.
"""
function PadeTaylor.germ_at(c::CriticalChart,t::Number;from=nothing,kwargs...)
    z = Complex{BigFloat}(t)
    a = isnothing(from) ? critical_state(c,z;kwargs...) : critical_angular_state(c,z;from,kwargs...)
    return _enclosed_germ(z,a)
end
