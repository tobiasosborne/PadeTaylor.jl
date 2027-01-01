# scripts/cap julia --project=lib/Painleve examples/connection.jl
using Painleve, PadeTaylor
import Nemo
include("oracles/airy_fredholm.jl")
include("oracles/tritronquee.jl")

function check_boxes(name, boxes, expected)
    @assert all(Nemo.contains(b,parent(b)(e)) for (b,e) in zip(boxes,expected))
    width = maximum(Float64(Nemo.radius(real(b))+Nemo.radius(imag(b)),RoundUp) for b in boxes)
    measured = maximum(abs(Complex{BigFloat}(BigFloat(real(b)),BigFloat(imag(b))) - e)
                       for (b,e) in zip(boxes,expected))
    println(name, "    max |Δ| = ", Float64(measured), "    largest L¹ radius = ", width)
    @assert width < 1e-30
end

for k in (3//4,1)
    f = airy_fredholm(0;kappa=k)
    s = stokes(PII(0),0,(f.q,f.dq))
    check_boxes("PII, Airy determinant k=$k", s, (-k,k,0))
    k == 1 && continue
    left = ablowitz_segur_connection(real(s[2]))
    println("    At −∞    d = ", left.d, "   phase = ", left.phase)
end

# The tritronquée oracle uses −z in place of z.
u,v = TritronqueeOracle.origin(300)
check_boxes("PI, tritronquée",stokes(PI(),0,(u,-v)),(im,im,0,0,im))

K = Nemo.AcbField(256)
s = stokes(PII(1//5),0,(1//7,1//11))
check_boxes("PII, monodromy about zero", (sum(s)+prod(s)-2K(im)*sinpi(K(1//5)),), (0,))
s = stokes(PIV(1//4,-1//8),0,(1//2,1//4)).multipliers
# Trace of the product of four shears times inverse formal monodromy.
a,b,c,d = s
w = exp(K(im)*Nemo.const_pi(Nemo.ArbField(256))*K(-5//4))
trace = (1+b*c)/w + (1+a*b+a*d+c*d+a*b*c*d)*w
check_boxes("PIV, monodromy about zero", (trace-2cospi(K(1//4)),), (0,))
