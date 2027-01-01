# scripts/cap julia --project=lib/Painleve examples/connection_inverse.jl
using Painleve, PadeTaylor
include("oracles/airy_fredholm.jl")
include("oracles/tritronquee.jl")

function check_inverse(e, coords, seed, oracle)
    @time g = inverse_monodromy(e,0,coords;seed)
    measured = maximum(abs,g.state .- oracle)
    println(e, "   |Δg| = ",Float64(measured), "   enclosed by ",Float64(g.error))
    @assert measured <= g.error < 1e-30
    A = Atlas(ODE(e),g;tol=big"1e-28",germ_tol=big"1e-36",kernel=PadeKernel(32,32))
    @assert iscovered(cover!(A,Segment(g.z,complex(big"1.0"))))
    return A
end

f = airy_fredholm(0)
A = check_inverse(PII(0),(-1,0),(0.37,-0.30),(f.q,f.dq))
println("Hastings–McLeod at 1   |Δ| = ",Float64(abs(A(1)-airy_fredholm(1).q)))

u,v = TritronqueeOracle.origin(300)
B = check_inverse(PI(),(0,0),(-0.2,0.3),(u,-v))
println("Tritronquée at 1   ", B(1))
