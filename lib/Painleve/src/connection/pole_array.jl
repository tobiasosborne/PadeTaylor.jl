# The first strings of complex PII poles. See pole_array.md.
export pii_array_chart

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
    init = (_to_box(a.value),_to_box(a.derivative))
    (u,v),j = _enclosed_walk(ODE(e),start,init,change,steps)
    f = _pole_field(_disc_equation(e),isodd(n) ? -sign : sign)
    q = inv(u)
    p = (-v*q^2-first(f(_CB(change),(q,_CB(0)))))/q^4
    y,k = _enclosed_walk(System(f,2),change,(q,p),finish,steps)
    chart = _proved_chart(PoleDisc(;order=steps),f,finish,y,nothing;tol=1e-30,germ_tol=1e-35,sheet=1)
    length(singularities(chart))==1 ||
        throw(DomainError(n,"The predicted point did not isolate a pole"))
    return Chart(chart.coordinate,chart.approximant;domain=chart.domain,profile=chart.profile,
                 provenance=(;waves=w,index=n,sign,start,change,ordinary=j,regular=k))
end
