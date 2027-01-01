# scripts/cap julia --project=lib/Painleve examples/connection_irregular_waves.jl
using Painleve, PadeTaylor
import Nemo
mid(x) = complex(BigFloat(real(x)),BigFloat(imag(x)))
width(x) = Float64(Nemo.radius(real(x))+Nemo.radius(imag(x)),RoundUp)

function compare(e,f,r)
    s = liftpath(ODE(e),[mid(f.z),mid(r.z)],(mid(f.value),mid(f.derivative));
                 punctures=(0,),order=112,tol=big"1e-66")
    δ = maximum(abs,s.state .- (mid(r.value),mid(r.derivative)))
    err = maximum(width,(f.value,f.derivative,r.value,r.derivative))
    println(e,"    |Δg| = ",Float64(δ),"   largest state radius ",err)
    @assert δ < 1e-40 && err < 1e-40
end

e = PV(1//8,-1//8,1//3,-1//2)
for (u,v) in ((1//8+im/32,1//12-im/64),(1//4,1//4))
    compare(e,pv_wave_state(e,256,u,v),pv_wave_state(e,250,u,v))
end

iii = PIII(1//10,-1//12,-1//4,1//4)
for (u,v) in ((1//8+im/32,1//12-im/64),(1//6,1//6))
    compare(iii,piii_wave_state(iii,256,u,v),piii_wave_state(iii,250,u,v))
end
