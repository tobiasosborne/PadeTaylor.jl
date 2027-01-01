# scripts/cap julia --project=lib/Painleve examples/connection_oblique.jl
using Painleve
import Nemo

# Boundary traces of the Picard character. The two independent
# powers both contract on a spiral, including Re σ=0 or 1.
function check_oblique(x)
    K = Nemo.AcbField(256)
    data = (;theta=(0,0,0,1),pairs=(x,0,K(im)*sqrt(K(5))))
    c = jimbo_chart(data)
    for (n,turns) in ((72,32),(96,48),(72,0))
        t = big(1)//big(10)^n
        q = iszero(turns) ? critical_angular_state(c,t;from=12,steps=84) : critical_state(c,t;turns)
        G = Nemo.AcbField(768)
        mid(z) = G(BigFloat(real(z)),BigFloat(imag(z)))
        ρ,A = mid(c.exponent),mid(c.amplitude)
        τ = G(im)*Nemo.elliptic_k(1-G(t))/Nemo.elliptic_k(G(t))+2turns
        a = log(-A*exp(ρ*log(G(16)))/4)/(2G(im)*Nemo.const_pi(Nemo.ArbField(768)))
        wp(z) = Nemo.weierstrass_p(z,τ)
        U = (wp(a+ρ*τ/2)-wp(τ/2))/(wp(G(1//2))-wp(τ/2))
        δ = abs(1-G(q.value)/U)
        println("trace ",x,"    turns ",turns,"   |Δq/q| ≤ ",Float64(δ,RoundUp))
        flush(stdout)
        @assert δ<(iszero(turns) ? 1e-30 : 1e-50)
    end
end
check_oblique(3)
check_oblique(-3)

# Both edges of the strips for III and V. Limit in the principal
# bank, evaluated independently by its exponential first integral.
function check_edges(e,upper)
    K = Nemo.AcbField(256)
    t = big(1)//big(10)^80
    α,β,γ,δ = K.(parameters(e))
    third = e isa Equation{3}
    λ = -K(im)/4
    ρ = upper ? 1+λ : (third ? -1 : 0)-λ
    c = CriticalChart(e,ρ,upper ? 32 : 1//32)
    a = critical_angular_state(c,t;from=12)
    if upper || third
        b,d = third ? (upper ? (β,δ) : (-α,-γ)) : (γ,2δ)
        B = b/λ^2
        C = (B^2+d/λ^2)/128
    else
        B = -(λ^2+2α+2β)/(2λ^2)
        C = (B^2-2α/λ^2)/128
    end
    X = exp(λ*log(K(t)))
    v,dv = 32X+B+C/X,λ*(32X-C/X)
    q = upper ? a.offset/t : (third ? inv(t*a.offset) : inv(a.offset))
    w = a.scaled_derivative/a.offset
    dq = q*(upper ? w-1 : (third ? -w-1 : -w))
    err = abs(q-v)+abs(dq-dv)
    println(third ? "III" : "V","   ρ = ",ComplexF64(Painleve._ordinary(ρ)),"   ",a.panels,
        " discs from 12 turns,  |Δv|+|Δv′| ≤ ",Float64(err,RoundUp))
    flush(stdout)
    @assert err<1e-30
end
for e in (PIII(1//5,1//3,1,-1),PV(1//8,-1//8,1//3,-1//2)), upper in (true,false)
    check_edges(e,upper)
end
