# scripts/cap julia --project=lib/Painleve examples/connection_blocks.jl
using Painleve
import Nemo

# Picard / Ashkin–Teller formula, https://arxiv.org/abs/1207.0787 §4.
# The normalization is τ/C(σ), and the nome is exp(−πK(1−t)/K(t)).
function picard(σ,s,t)
    K = Nemo.AcbField(512)
    σ,s,t = K(σ),K(s),K(t)
    logq = -Nemo.const_pi(Nemo.ArbField(512))*Nemo.elliptic_k(1-t)/Nemo.elliptic_k(t)
    a = sum((-s)^n*exp((n+σ)^2*logq) for n in -5:5)
    b = sum(exp(n^2*logq) for n in -5:5)
    return exp(σ^2*log(K(16))-log(t*(1-t))/8)*a/b
end

for t in (big"1e-18",big"1e-19")
    σ,s = 1//5,2+im
    got = gil_tau(ntuple(_ -> 1//4,4),σ,s,t)
    ref = picard(σ,s,t)
    e = Float64(abs(Nemo.midpoint(real(got))-Nemo.midpoint(real(ref)))+
                abs(Nemo.midpoint(imag(got))-Nemo.midpoint(imag(ref))))
    r = Float64(Nemo.radius(real(got))+Nemo.radius(imag(got)),RoundUp)
    println("VI, Picard τ at ",Float64(t),"   |Δ|₁ = ",e,"   radius ",r)
    @assert Nemo.contains(got,ref) && r < 1e-30
    for theta in ((1//4,1//5),(1//4,1//5,1//8))
        a = gil_tau(theta,σ,s,t)
        b = gil_tau(theta,σ,s,t;order=7,modes=3)
        println(length(theta)==2 ? "III′₁" : "V","   difference on refinement ≤ ",
            Float64(abs(a-b),RoundUp))
        @assert Nemo.overlaps(a,b)
    end
end
