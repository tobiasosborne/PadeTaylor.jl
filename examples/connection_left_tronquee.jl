# scripts/cap julia --project=lib/Painleve examples/connection_left_tronquee.jl
using PadeTaylor, Painleve
import Nemo

function check_left(α,h)
    s = pii_left_stokes(α,h)
    @assert Nemo.contains_zero(pii_left_amplitude(α,s)-h)
    A = pii_tronquee_left(α,h;T=BigFloat,tol=big"1e-36")
    c = first(filter(c->c.domain isa Disc,collect(A)))
    g = germ_at(A.problem,c,center(c))
    t = stokes(PII(α),g.z,Tuple(g.state))
    d = maximum(Float64(abs(x-y),RoundUp) for (x,y) in zip(t,s))
    println("α = ",α,"   h = ",h,"   s₂ = ",ComplexF64(Painleve._ordinary(s[3])),"   max |Δs| ≤ ",d)
    @assert d<1e-30
    flush(stdout)
end
check_left(1//3,1//5)
check_left(-1//6,1//8+im//16)
