# scripts/cap julia --project=lib/Painleve examples/connection_clarkson.jl
using Painleve
import Nemo
K = Nemo.AcbField(256)
R = Nemo.ArbField(256)
p = sqrt(Nemo.const_pi(R))
for h in (1//4,1,3//2)
    κ = R(h)/p
    # Read away from the point used to derive the spectral ratio.
    z = R(1)/4
    u = κ*exp(-z^2)/(1-κ*p*real(Nemo.erfc(K(z)))/2)
    data = stokes(PIV(1,0),1//4,(u,-2z*u-u^2))
    ends = clarkson_mcleod(data)
    @assert Nemo.contains_zero(ends.right-K(κ))
    if h == 1
        @assert isnothing(ends.left)
    else
        @assert Nemo.contains_zero(ends.left-K(κ/(1-R(h))))
    end
    r = Nemo.radius(real(ends.right))+Nemo.radius(imag(ends.right))
    println("κ√π = ",h,"   right amplitude error ",abs(Float64(Nemo.midpoint(real(ends.right))-Nemo.midpoint(κ))),
        "   radius ",Float64(r),"   left ",isnothing(ends.left) ? "−2z" : string(ends.left))
    @assert r < 1e-30
end
