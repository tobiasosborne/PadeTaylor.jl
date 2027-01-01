# scripts/cap julia --project=lib/Painleve examples/connection_unseeded.jl
using Painleve, PadeTaylor
include("oracles/airy_fredholm.jl")
include("oracles/tritronquee.jl")

function check(e,t,data,reference;kwargs...)
    g = inverse_monodromy(e,t,data;kwargs...)
    δ = maximum(abs,g.state .- reference)
    println(e," at ",t,"    |Δg| = ",Float64(δ),"   enclosed by ",Float64(g.error))
    flush(stdout)
    @assert δ <= g.error < 1e-30
end

# The real oscillatory logarithm hits the cut for Hastings–McLeod.
# Enter from the next ray instead, then certify with the spectral map.
f = airy_fredholm(0)
check(PII(0),0,(-1,1,0),(f.q,f.dq);ray=1)
for (e,t,state) in ((PII(1//12),0,(0.125+0.03125im,0.0625+0.015625im)),
                    (PIII(1//5,1//3,1,-1),0.5,(1+im/8,9/8+im/4)),
                    (PIV(1//4,-1//8),0,(1//2,1//4)),
                    (PV(1//8,-1//8,1//3,-1//2),0.5,(2+im/2,1+im/2)),
                    (PVI(1//8,-1//8,1//8,3//8),0.5,(0.75+0.125im,0.25-0.125im)))
    check(e,t,monodromy_data(e,t,state),state)
end
u,v = TritronqueeOracle.origin(300)
check(PI(),0,(im,im,0,0,im),(u,-v))
