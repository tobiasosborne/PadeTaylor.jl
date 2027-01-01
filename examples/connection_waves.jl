# scripts/cap julia --project=lib/Painleve examples/connection_waves.jl
using Painleve, PadeTaylor
import Nemo
mid(x) = complex(BigFloat(real(x)),BigFloat(imag(x)))
width(x) = Float64(Nemo.radius(real(x))+Nemo.radius(imag(x)),RoundUp)

function compare_waves(α)
    e = PII(α)
    state = big.((0.125+0.03125im,0.0625+0.015625im))
    s = stokes(e,0,state)
    for ray in 0:2
        w = pii_waves(s;ray)
        r = pii_wave_state(e,48,w)
        g = liftpath(ODE(e),[mid(r.z),0],(mid(r.value),mid(r.derivative));
                     punctures=(2im,),order=112,tol=big"1e-64")
        δ = Float64(maximum(abs,g.state .- state))
        err = max(width(r.value),width(r.derivative))
        println(e,"   ray ",ray,"    radius at |z| = 48   ",err,"   |Δg(0)| = ",δ)
        @assert err < 1e-40 && δ < 1e-40
    end
end
compare_waves(0)
compare_waves(1//12)
compare_waves(1//23+im/34)

function compare_pi()
    state = big.((0.0625+0.03125im,0.125-0.015625im))
    s = stokes(PI(),0,state)
    for ray in 0:4
        r = pi_wave_state(48,pi_waves(s;ray))
        g = liftpath(ODE(PI()),[mid(r.z),0],(mid(r.value),mid(r.derivative));
                     punctures=(2im,),order=112,tol=big"1e-64")
        δ = Float64(maximum(abs,g.state .- state))
        err = max(width(r.value),width(r.derivative))
        println("PI    ray ",ray,"    radius at |z| = 48   ",err,"   |Δg(0)| = ",δ)
        @assert err < 1e-40 && δ < 1e-40
    end
end
compare_pi()
