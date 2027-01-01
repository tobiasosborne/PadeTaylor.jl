# scripts/cap julia --project=lib/Painleve examples/connection_matching.jl
using Painleve, PadeTaylor
import Nemo
K = Nemo.AcbField(256)
mid(x) = complex(BigFloat(real(x)),BigFloat(imag(x)))

function check_matching(e,L,ρ=2//5)
    initial = CriticalChart(e,ρ,L)
    s = -big"32.0"
    g = critical_state(initial,exp(s);order=24)
    u = e isa Equation{3} ? mid(g.value) : mid(g.value-1)
    w = mid(g.scaled_derivative)/u
    α,β,γ,δ = parameters(e)
    # Independent nonlinear transport using log q or log(q−1).
    eq = System(2) do z,p
        f,v = p
        x,y,τ = exp(f),exp(z-f),exp(z)
        q = x+1
        dv = e isa Equation{3} ? α*τ*x+β*y+γ*(τ*x)^2+δ*y^2 :
             x*v^2/(2q)+x*(α*q+β/q)+γ*y*q+δ*y^2*q*(q+1)
        (v,dv)
    end
    t = big"0.0625"
    f,v = liftpath(eq,[s,log(t)],(log(u),w);order=112,tol=big"1e-68",punctures=(0,)).state
    state = (e isa Equation{3} ? exp(f) : 1+exp(f),exp(f)*v/t)
    d = monodromy_data(e,t,state)
    chart = monodromy_chart(e,d)
    @assert Nemo.contains_zero(chart.exponent-K(ρ))
    @assert Nemo.contains_zero(chart.amplitude-K(L))
    @assert Float64(abs(chart.amplitude-K(L)),RoundUp) < 1e-30
    println(e,"    |Δρ| = ",Float64(abs(mid(chart.exponent)-ρ)),
        "    |ΔA| = ",Float64(abs(mid(chart.amplitude)-L)))
end
check_matching(PIII(1//5,1//3,1,-1),2)
check_matching(PV(1//8,-1//8,1//3,-1//2),2)
check_matching(PIII(1//5,1//3,1,-1),2+im,2//5+im*(1//16))
check_matching(PV(1//8,-1//8,1//3,-1//2),2+im,2//5+im*(1//16))
# The other half of the PIII strip and rotated irregular rays.
check_matching(PIII(1//5,1//3,1+im/4,-1-im/8),1+im,-1//4+im*(1//16))
check_matching(PV(1//8,-1//8,1//3,-1//2+im/4),2+im,2//5+im*(1//16))
check_matching(PIII(1//10,-1//12,-1//4,1//4),1+im/8,1//4)
check_matching(PV(1//8,-1//8,1//3,1//2),2+im,2//5+im*(1//16))
