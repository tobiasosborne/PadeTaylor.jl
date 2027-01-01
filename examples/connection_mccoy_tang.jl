# scripts/cap julia --project=lib/Painleve examples/connection_mccoy_tang.jl
# The PV Bose gas sigma equation and cubic initial coefficient
# are (54),(57) in https://arxiv.org/abs/1111.2972.
using PadeTaylor, Painleve
import Nemo
function start(ξ,x,n=160)
    a = zeros(BigFloat,n+1)
    a[3] = -big"1.0"/3
    a[4] = ξ/(6BigFloat(π))
    for j in 4:n
        v = 4*(3-j)*a[j-1]
        for i in 2:j-2
            v += (4-6i)*(j-i)*a[i+1]*a[j-i+1]
        end
        a[j+1] = v/(j*(j-3)*(j+1))
    end
    return ntuple(3) do k
        sum(prod(j-d for d in 0:k-2;init=1)*a[j+1]*x^(j-k+1) for j in k-1:n)
    end
end

function compare_bose(ξ,L)
    eq = ODE((x,y,u,v) -> (2x+4u+4*(y-x*u)*(x+u)-2x*u^2-x*v)/x^2;order=3)
    x = big"0.25"
    state = start(ξ,x)
    y,u,v = real.(liftpath(eq,[x,L],state;punctures=(0,),order=128,tol=big"1e-66").state)
    f = pv_bose_sigma(L,ξ)
    R = Nemo.ArbField(256)
    δ = (f.value-R(y),f.derivative-R(u),f.second-R(v))
    err = maximum(t -> Float64(abs(Nemo.midpoint(t))),δ)
    radius = maximum(t -> Float64(Nemo.radius(t),RoundUp),δ)
    println("ξ = ",Float64(ξ),"   x = ",Float64(L),"   |Δ(σ,σ′,σ″)| = ",err,"   radius ",radius)
    @assert all(Nemo.contains_zero,δ) && radius < 1e-30
end

for ξ in (big"2.0",big"3.0",big"1.5")
    compare_bose(ξ,big"80.0")
end
