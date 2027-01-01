# The first strings of complex PII poles. See pole_array.md.
export pii_array_chart, pole_array_chart

_to_box(t::Nemo.ArbFieldElem) = Ball(BigFloat(t,RoundDown),BigFloat(t,RoundUp))
_to_box(t::_AC) = complex(_to_box(real(t)),_to_box(imag(t)))

# A short normal traverse in the physical coordinate. Each step
# uses a fresh derivative majorant on a Picard box.
function _enclosed_walk(eq,z,y,target,order)
    for j in 1:512
        z==target && return y,j-1
        a = validated_taylor(eq,z,y;order)
        r = a.radius/5
        δ = target-z
        z = abs(δ)<=r ? target : z+r*δ/abs(δ)
        y = enclose_state(a,z)
    end
    throw(DomainError(target,"Too many steps on the transverse path"))
end

"""
    pii_array_chart(e,s,n; sign=1, ray=0, bits=256, order=64, steps=80, offset=3)

From Stokes data or a pair of complex waves obtain a chart enclosing
a pole near phase cell n of one of the first two complex pole strings.
Choose the growing harmonic by sign=±1. The cell predicts the centre
only. A successful result proves exactly one pole in the returned
disc by a regular coordinate and encloses its position in
`only(singularities(c))`. The branch label applies to the wave marking.
"""
function pii_array_chart(e::Equation{2},data,n::Integer;sign::Integer=1,ray::Integer=0,
        bits=256,order=64,steps=80,offset=3)
    sign in (-1,1) && n>0 && offset>1 && order>1 && steps>1 || throw(DomainError(n))
    K = Nemo.AcbField(bits)
    i = K(im)
    w = hasproperty(data,:plus) ? data : pii_waves(K.(data);ray)
    P,Q = K(w.plus),K(w.minus)
    b = 2P*Q
    M = sign==1 ? P : Q
    abs(imag(b))<1//2 && !Nemo.contains_zero(M) ||
        throw(DomainError(M,"Need a growing harmonic in the open wave strip"))
    π₀ = _pi(P)
    ω = exp(2i*π₀*w.ray/3)
    d = n*π₀+sign*π₀/2-i*sign*log(2/M)
    t = d
    for _ in 1:8
        t = d+(b-i*sign/2)*log(3t/2)
    end
    # From here on the predicted path is rounded deliberately.
    # No asymptotic accuracy assumption on its endpoints is used.
    at(h) = _ordinary(-ω*exp(2log(3*(t+i*sign*h)/2)/3))
    start,change,finish = at(offset),at(1//2),at(0)
    a = pii_wave_state(e,-K(start)/ω,w;order,bits,balance=true)
    return _array_finish(e,a,w,n,sign,start,change,finish,steps)
end

function _array_finish(e,a,w,n,sign,start,change,finish,steps)
    init = (_to_box(a.value),_to_box(a.derivative))
    state,j = _enclosed_walk(ODE(e),start,init,change,steps)
    if e isa Equation{5} && !iszero(parameters(e)[1])
        f = _PairPole(_disc_equation(e))
        u,v = state
        q,p = inv(u),-v/u^2
        H = (p^2-2parameters(f.e)[1]/_CB(change)^2)/q
        y,k = _enclosed_walk(System(f,3),change,(q,p,H),finish,steps)
        return _array_chart(f,y,finish,steps,(;waves=w,index=n,sign,start,change,ordinary=j,regular=k))
    end
    g = Germ(change,state)
    field = _disc_equation(e)
    f,y0 = argmin(pair->absbound(last(last(pair))),[_pole_lift(field,g,σ) for σ in (1,-1)])
    y,k = _enclosed_walk(System(f,2),change,y0,finish,steps)
    return _array_chart(f,y,finish,steps,(;waves=w,index=n,sign,start,change,ordinary=j,regular=k))
end

function _array_chart(f,y,finish,steps,provenance)
    chart = _proved_chart(PoleDisc(;order=steps),f,finish,y,nothing;tol=1e-30,germ_tol=1e-35,sheet=1)
    length(singularities(chart))==(f isa _PairPole ? 2 : 1) ||
        throw(DomainError(finish,"The predicted point did not isolate a pole"))
    return Chart(chart.coordinate,chart.approximant;domain=chart.domain,profile=chart.profile,provenance)
end

"""
    pole_array_chart(m::WaveTail, n; sign=1, family=1, steps=80, offset=4)

Read a disc of the first pole strings of the marked end m. The
harmonic chosen by sign determines the transverse direction. In IV
family=±1 selects one of the two pole strings on that side. The
predictors only choose the path. On success the disc carries a
proved pole count and interval state reads, conditional on the
input amplitude errors. See pole_array.md.
"""
function pole_array_chart(m::WaveTail,n::Integer;sign::Integer=1,family::Integer=1,steps=80,offset=4)
    sign in (-1,1) && family in (-1,1) && n>0 && offset>1 && steps>1 || throw(DomainError(n))
    w,e = m.waves,m.equation
    a = w.plus isa _AC ? w.plus : w.minus
    K = a isa _AC ? parent(a) : Nemo.AcbField(precision(BigFloat))
    i = K(im)
    P,Q = K(w.plus),K(w.minus)
    M = sign==1 ? P : Q
    Nemo.contains_zero(M) && throw(DomainError(M,"Need a growing harmonic"))
    π₀ = _pi(P)
    if e isa Equation{1}
        b = 2P*Q
        θ = (2n+sign)*π₀
        C,c = sqrt(K(30)),1
        ω = exp(2i*π₀*w.ray/5)
        k = 4sqrt(sqrt(K(24)))/5
        position = t->-ω*exp(4log(t/k)/5)
    elseif e isa Equation{2}
        b = 2P*Q
        θ = n*π₀+sign*π₀/2
        C,c = K(2)*sqrt(K(3//2)),3//2
        ω = exp(2i*π₀*w.ray/3)
        position = t->-ω*exp(2log(3t/2)/3)
    elseif e isa Equation{4}
        b = sqrt(K(3))*P*Q/2
        θ = 2n*π₀+sign*family*π₀/3
        C,c = 2sqrt(sqrt(K(3))),6
        ω = i^mod(w.ray,4)
        position = t->-ω*sqrt(t*sqrt(K(3)))
    else
        if e isa Equation{3}
            _,ω,g,d,_ = _piii_parameters(e,K,get(w,:branch,0),w.orientation)
            b = d/2-g-P*Q
        else
            ω = w.orientation*sqrt(-K(parameters(e)[4])/2)
            b = P*Q
        end
        θ = 2n*π₀
        C,c = K(2),1
        position = t->t/ω
    end
    abs(imag(b))<1//2 || throw(DomainError(b,"Outside the open wave strip"))
    phase = θ-i*sign*log(C/M)+b*log(K(c))
    t = phase
    for _ in 1:8
        t = phase+(b-i*sign/2)*log(t)
    end
    at(h) = _ordinary(position(t+i*sign*h))
    start,change,finish = at(offset),at(1//3),at(0)
    return _array_finish(e,m.evaluate(start),w,n,sign,start,change,finish,steps)
end

# A single regular chart for a close pair of opposite PV residues.
struct _PairPole{E}
    e::E
end
_multiplicity(::_PairPole) = 1
function (f::_PairPole)(z,(q,v,H))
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
