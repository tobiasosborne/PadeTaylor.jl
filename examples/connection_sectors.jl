# scripts/cap julia --project=lib/Painleve examples/connection_sectors.jl
using Painleve
import Nemo

function check_sector(e,z,s)
    a = tronquee_state(e,z,s;bank=:upper)
    b = tronquee_state(e,z,s;bank=:lower)
    Δ = (a.value-b.value,a.derivative-b.derivative)
    println(e," at ",z," both banks   max difference incl. errors ",Float64(maximum(abs,Δ)))
    @assert all(Nemo.contains_zero,Δ)
    @assert maximum(abs,Δ)<1e-30
    return a
end
s = (0,im-1//3,im,im,1//3)
a = check_sector(PI(),-48,s)
y = pi_tronquee_ray(-48,1//3)
@assert Nemo.contains_zero(a.value-y.value)
@assert Nemo.contains_zero(a.derivative-y.derivative)
check_sector(PII(0),48,(-1//2,1//2,0))
K = Nemo.AcbField(256)
α = 1//10
check_sector(PII(α),48,(K(1//3),2K(im)*sinpi(K(α))-1//3,0))

# A relative test where the exponentially small term is the whole
# solution. At this angle the first nonlinear correction is negligible.
for j in -2:2
    z = 48cispi(BigFloat(j)/8)
    r = tronquee_state(PII(0),z,(-1//2,1//2,0))
    local a = K(z)
    ai = Nemo.airy_ai(a)/2
    δ = abs(1-r.value/ai)
    println("arg z / π = ",j/8,"    |1−2q/Ai| ≤ ",Float64(δ,RoundUp))
    @assert δ<1e-30
end
