# scripts/cap julia --project=lib/Painleve examples/connection_kapaev.jl
using Painleve, PadeTaylor
import Nemo
include("oracles/tritronquee.jl")

# Compute the difference independently by initial-value transport from
# the rotated tritronquée at zero. It loses two exponential factors.
function compare_kapaev(x)
    u,v = TritronqueeOracle.origin(650)
    ω = cispi(BigFloat(2)/5)
    initial = (ω^2*u,-ω^3*v)
    z = -BigFloat(x)
    d = stokes(PI(),0,initial)
    @assert Nemo.contains_zero(d[1]) && Nemo.contains_zero(d[5])
    y,p = liftpath(ODE(PI()),[zero(z),z],initial;punctures=(im,),order=190,tol=big"1e-160").state
    K = Nemo.AcbField(256)
    δ,δp = K(conj(y)-y),K(conj(p)-p)
    a = pi_tronquee_ray(z,im)
    println("x = ",x,"    |jump| = ",Float64(abs(δ)),
        "    leading |Δ|/jump = ",Float64(abs(1-a.leading/δ)),
        "    corrected |Δ|/jump ≤ ",Float64(abs(1-a.correction/δ),RoundUp))
    @assert Nemo.contains_zero(a.correction-δ) && Nemo.contains_zero(a.correction_derivative-δp)
    @assert Float64(abs(1-a.correction/δ),RoundUp) < 1e-30
end
setprecision(BigFloat,640) do
    compare_kapaev(24)
end
