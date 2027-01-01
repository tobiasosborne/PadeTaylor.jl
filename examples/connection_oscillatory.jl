# scripts/cap julia --project=lib/Painleve examples/connection_oscillatory.jl
using Painleve, PadeTaylor
import Nemo
include("oracles/airy_fredholm.jl")

function compare_ray(k,x)
    p = ablowitz_segur_connection(k)
    a = pii_oscillatory(x,p.d,p.phase)
    b = pii_oscillatory(x,p.d,p.phase;order=56)
    @assert Nemo.overlaps(a.value,b.value) && Nemo.overlaps(a.derivative,b.derivative)
    u = BigFloat(a.value),BigFloat(a.derivative)
    err = Float64(Nemo.radius(a.value)+Nemo.radius(a.derivative),RoundUp)
    # The oscillatory chart is seeded only by the two connection
    # parameters. Carry the state back, then ask the Airy determinant.
    g = liftpath(ODE(PII(0)),BigFloat[x,0],u;punctures=(im,),order=112,tol=big"1e-64")
    f = airy_fredholm(0;kappa=k)
    δ = maximum(abs,g.state .- (f.q,f.dq))
    println("k = ",k,"   at ",x,"   state radius ",err,"   |Δg(0)| = ",Float64(δ))
    @assert err < 1e-35 && δ < 1e-34
end
compare_ray(3//4,-48)
compare_ray(-1//2,-44)

# No Airy condition. Neither coordinate of the germ is constrained.
function check_real_germ()
    e = PII(0)
    state = (big"0.1",big"0.08")
    p = pii_left(stokes(e,0,state))
    a = pii_oscillatory(-48,p.d,p.phase)
    b = liftpath(ODE(e),BigFloat[-48,0],(BigFloat(a.value),BigFloat(a.derivative));
        punctures=(im,),order=112,tol=big"1e-64")
    δ = maximum(abs,b.state .- state)
    println("Unrestricted real germ    d = ",Float64(p.d),"   phase = ",Float64(p.phase),
        "   |Δg(0)| = ",Float64(δ))
    @assert δ < 1e-34
end
check_real_germ()
