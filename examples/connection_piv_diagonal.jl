# scripts/cap julia --project=lib/Painleve examples/connection_piv_diagonal.jl
using Painleve, PadeTaylor
import Nemo

function check_diagonal(α,β,h)
    P = piv_diagonal_products(α,β,h)
    @assert Nemo.contains_zero(piv_diagonal_amplitude(α,β,P)-h)
    A = piv_tronquee(α,β,h;c=-2//3,T=BigFloat,tol=big"1e-36")
    c = first(filter(c->c.domain isa Disc,collect(A)))
    g = germ_at(A.problem,c,center(c))
    p = stokes(PIV(α,β),g.z,Tuple(g.state)).products
    d = maximum(Float64(abs(x-y),RoundUp) for (x,y) in zip(P,p))
    println("α = ",α,"   β = ",β,"   h = ",h,"   s₀s₁ = ",ComplexF64(Painleve._ordinary(P[1])),
            "   max |Δproduct| ≤ ",d)
    @assert d<1e-30
    flush(stdout)
end
check_diagonal(1//3,-2//9,1//5)
check_diagonal(-1//6,1//7,im//4)
