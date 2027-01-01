# scripts/cap julia --project=lib/Painleve examples/connection_hastings.jl
using Painleve, PadeTaylor
import Nemo
include("oracles/airy_fredholm.jl")

# The comparison loses about 89 digits to the unstable mode. Only
# the independent Fredholm and transport calculation needs guard bits.
function compare_hastings()
    ref = setprecision(BigFloat,640) do
        f = airy_fredholm(0)
        liftpath(ODE(PII(0)),BigFloat[0,-36],(f.q,f.dq);
                 punctures=(im,),order=200,tol=big"1e-166").state
    end
    f = hastings_mcleod_left(-36)
    δ = maximum(abs,(BigFloat(f.value),BigFloat(f.derivative)) .- ref)
    err = Float64(max(Nemo.radius(f.value),Nemo.radius(f.derivative)),RoundUp)
    println("Hastings–McLeod at −36    |Δg| = ",Float64(δ),"   radius ",err)
    @assert maximum(abs,imag.(ref)) < 1e-60
    R = Nemo.ArbField(640)
    @assert Nemo.contains(f.value,R(real(ref[1]))) && Nemo.contains(f.derivative,R(real(ref[2])))
    @assert err < 1e-35
end
compare_hastings()
