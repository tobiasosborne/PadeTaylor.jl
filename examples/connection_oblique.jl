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
