# scripts/cap julia --project=lib/Painleve examples/connection_critical.jl
using Painleve, PadeTaylor
import Nemo
K = Nemo.AcbField(256)
width(x) = Float64(Nemo.radius(real(x))+Nemo.radius(imag(x)),RoundUp)
mid(x) = complex(BigFloat(real(x)),BigFloat(imag(x)))

# Two exact solutions with different branches. III reduces to Liouville
# in log t. For V, (√q−1)/(√q+1) is a power when all parameters vanish.
t = big"1e-14"
H = Nemo.AcbField(512)
for turns in (0,1)
    ρ = H(2//5)
    x = exp(ρ*(log(H(t))+2turns*H(im)*Nemo.const_pi(Nemo.ArbField(512))))
    a = H(t)*x/(2*(1+ρ)^2)
    for (e,q) in ((PIII(1,0,0,0),x/(1-a)^2),(PV(0,0,0,0),((1+x/4)/(1-x/4))^2))
        d = critical_state(CriticalChart(e,2//5,1),t;turns)
        println(e,"    turn ",turns,"   |Δ| = ",Float64(abs(mid(d.value-q))),"   radius ",width(d.value))
        @assert Nemo.contains(d.value,q) && width(d.value)<1e-40
    end
end

# Generic PVI. Independent nonlinear transport in the log of t and q.
# This is the change of variables of examples/pvi_character.jl.
function compare_jimbo()
    a,b,c,d = (complex(13,3)//64,21//64,17//64,13//16)
    θ = (a,b,c,d)
    α,β,γ,δ = (d-1)^2/2,-a^2/2,c^2/2,(1-b^2)/2
    e = PVI(α,β,γ,δ)
    q,v = complex(big"53.0",big"13.0")/64,complex(big"35.0",-big"11.0")/64
    τ = big"0.5"
    data = monodromy_data(e,τ,(q,v);theta=θ)
    check_jimbo_end(data,0,:lower,θ,q,v)
    check_jimbo_end(data,1,:lower,(c,b,a,d),1-q,v)
    for side in (:lower,:upper)
        via = complex(1,side === :lower ? -τ : τ)
        Q,V = liftpath(ODE(e),[τ,via,2],(q,v);punctures=(0,1),order=128,tol=big"1e-70").state
        check_jimbo_end(data,Inf,side,(a,c,b,d),Q/2,Q-2V)
    end
end
function check_jimbo_end(data,at,side,(a,b,c,d),q,v)
    α,β,γ,δ = (d-1)^2/2,-a^2/2,c^2/2,(1-b^2)/2
    τ = big"0.5"
    chart = jimbo_chart(data;at,side)
    ρ = real(mid(chart.exponent))
    s = at == 0 ? -big"48.0" : -22/min(ρ,1-ρ)
    f = critical_state(chart,exp(s);order=22)
    eq = System(2) do l,u
        h,w = u
        z,Q,r = exp(l),exp(h),exp(l-h)
        dw = (Q/(Q-1)+r/(1-r))*w^2/2-(z/(z-1)+r/(1-r))*w+
            (Q-1)*(1-r)/(z-1)^2*(α*Q+β*r+γ*Q*(z-1)/(Q-1)^2+δ*r*(z-1)/(1-r)^2)
        (w,dw)
    end
    p = liftpath(eq,[log(τ),s],(log(q),τ*v/q);punctures=(0,),order=128,tol=big"1e-70")
    h,w = p.state
    lead = mid(chart.amplitude*exp(chart.exponent*K(s)))
    println("PVI at ",at," (",side,")   leading relative error ",Float64(abs(lead/exp(h)-1)),
        "   order ",f.order,"  ",Float64(abs(mid(f.value)/exp(h)-1)),
        "   relative radius ",width(f.value/K(exp(h))))
    @assert Nemo.contains_zero(f.value-K(exp(h)))
    @assert Nemo.contains_zero(f.scaled_derivative-K(w*exp(h)))
    @assert width(f.value/K(exp(h))) < 1e-30
end
compare_jimbo()

function compare_mtw()
    λ = 1//5
    chart = mccoy_tracy_wu(λ)
    s = -big"32.0"
    f = critical_state(chart,exp(s);order=20)
    # Start with the Bessel term alone, well inside the decaying tail.
    L = big"48.0"
    y = 2λ*mid(Nemo.bessel_k(H(0),H(L)))
    v = -2λ*L*mid(Nemo.bessel_k(H(1),H(L)))
    ode = ODE((z,u,p) -> exp(2z)*sinh(2u)/2;order=2)
    ψ,w = liftpath(ode,[log(L),s],(y,v);punctures=(im,),maxstep=0.08,order=112,tol=big"1e-90").state
    measured = abs(mid(f.value)/exp(-ψ)-1)
    println("McCoy–Tracy–Wu    relative |Δ| = ",Float64(measured),
            "   |Δ log slope| = ",Float64(abs(mid(f.scaled_derivative/f.value)+w)))
    @assert measured < 1e-35 && abs(mid(f.scaled_derivative/f.value)+w) < 1e-35
end
setprecision(compare_mtw,BigFloat,384)
