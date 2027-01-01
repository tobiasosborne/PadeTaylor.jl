# scripts/cap julia --project=lib/Painleve examples/connection_roundtrip.jl
using Painleve, PadeTaylor
import Nemo
function roundtrip(e)
    t = big"0.5"
    state = (big"0.75",big"0.2")
    data = monodromy_data(e,t,state)
    target = monodromy_coordinates(e,data)
    g = inverse_monodromy(e,t,target;seed=(0.7501,0.1999))
    measured = maximum(abs,state .- g.state)
    println(e,"   |Δg| = ",Float64(measured),"   radius ",Float64(g.error))
    flush(stdout)
    @assert measured <= g.error < 1e-30
end
for e in (PIII(1//5,1//3,1,-1),PIV(1//4,-1//8),PV(1//8,-1//8,1//3,-1//2),PVI(1//8,-1//8,1//8,3//8))
    roundtrip(e)
end
