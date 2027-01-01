# scripts/cap julia --project=lib/Painleve examples/connection_piv_small.jl
using Painleve, PadeTaylor
import Nemo

function check_small(α,c₀,h)
    β=-2c₀^2
    P = piv_small_products(α,c₀,h)
    @assert Nemo.contains_zero(piv_small_amplitude(α,c₀,P)-h)
    A = piv_tronquee(α,β,h;c=c₀,power=-1,T=BigFloat,tol=big"1e-36")
    c = first(filter(c->c.domain isa Disc,collect(A)))
    g = germ_at(A.problem,c,center(c))
    p = stokes(PIV(α,β),g.z,Tuple(g.state)).products
    d = maximum(Float64(abs(x-y),RoundUp) for (x,y) in zip(P,p))
    println("α = ",α,"   β = ",β,"   h = ",h,"   s₀s₁ = ",ComplexF64(Painleve._ordinary(P[1])),
            "   max |Δproduct| ≤ ",d)
    @assert d<1e-30
    flush(stdout)
end
check_small(1//4,1//3,1//5)
check_small(-1//6,-1//3,im//4)
