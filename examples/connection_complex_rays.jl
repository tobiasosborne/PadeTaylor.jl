# scripts/cap julia --project=lib/Painleve examples/connection_complex_rays.jl
using Painleve, PadeTaylor
import Nemo

# One wave grows like t^0.2 on the real axis. Check it from a
# balanced contour by independent continuation of the scalar equation.
function compare_rays(e)
    K = Nemo.AcbField(256)
    w = (;plus=K(1//4),minus=K(2im//5),ray=0)
    state(x;kw...) = e isa Equation{1} ? pi_wave_state(x,w;kw...) : pii_wave_state(e,x,w;kw...)
    mid(y) = complex(BigFloat(real(y)),BigFloat(imag(y)))
    for x in big.((256,1000000))
        a = state(x;balance=true)
        b = state(x;order=56)
        Δ = (a.value-b.value,a.derivative-b.derivative)
        println(e," at −",Int(x),"   |Δ| including enclosures ",Float64(maximum(abs,Δ)))
        @assert all(Nemo.contains_zero,Δ) && maximum(abs,Δ)<1e-30
    end
    x = BigFloat(256)
    T = e isa Equation{1} ? 4sqrt(sqrt(24x))*x/5 : 2x*sqrt(x)/3
    c = e isa Equation{1} ? T : 3T/2
    z = x*exp(log(1+im*log(c)/(5T))*(e isa Equation{1} ? 4//5 : 2//3))
    u = state(z;balance=false)
    g = liftpath(ODE(e),[-z,-x],(mid(u.value),mid(u.derivative));
        punctures=(im,),order=128,tol=big"1e-64")
    v = state(x)
    δ = maximum(abs,g.state .- mid.((v.value,v.derivative)))
    println("Independent continuation from ",ComplexF64(-z),"    |Δ| = ",Float64(δ))
    @assert δ<big"1e-30"
end
compare_rays(PI())
compare_rays(PII(1//10))

function irregular_rays()
    u,v = 1//4,im//2
    for (e,f) in ((PIII(0,0,-1//4,1//4),piii_wave_state),
                  (PIV(1//6,-1//8),piv_wave_state),
                  (PV(1//8,-1//4,1//7,-2),pv_wave_state))
        for x in (4096,1000000)
            a = f(e,x,u,v;balance=true,order=48)
            b = f(e,x,u,v;order=56)
            Δ = (a.value-b.value,a.derivative-b.derivative)
            println(e," at distance ",x,"   |Δ| including enclosures ",Float64(maximum(abs,Δ)))
            @assert all(Nemo.contains_zero,Δ) && maximum(abs,Δ)<1e-30
        end
    end
end
irregular_rays()
