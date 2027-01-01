# scripts/cap julia --project=lib/Painleve examples/connection_regular.jl
using Painleve, PadeTaylor
import Nemo
K = Nemo.AcbField(256)
width(x) = Float64(Nemo.radius(real(x))+Nemo.radius(imag(x)),RoundUp)
mid(x) = complex(BigFloat(real(x)),BigFloat(imag(x)))
function check_trace(x)
    @assert Nemo.contains_zero(x) && width(x) < 1e-30
    return Float64(abs(mid(x)))
end

function check_direct(e)
    t = big"0.5"
    state = (big"0.75",big"0.2")
    d = monodromy_data(e,t,state)
    # Check the marking of regular meridians and the signs of both
    # irregular exponents. The turn in μ=1/λ reverses orientation.
    trace = if e isa Equation{3}
        w = map(m -> exp(2K(im)*Nemo.const_pi(Nemo.ArbField(256))*m),d.exponents)
        v = (1 ./ w) .+ w .* (1 .+ d.invariants[1:2])
        check_trace(v[1]-v[2])
    else
        maximum(enumerate(d.loops)) do (j,M)
            h = e isa Equation{6} ? d.theta[j]/2 : d.exponents[j]
            check_trace(M[1]+M[4]-2cospi(2h))
        end
    end
    # An independent nonlinear continuation in z.
    dest = big"0.515625" + big"0.015625"*im
    punctures = e isa Equation{6} ? (0,1) : (0,)
    p = liftpath(ODE(e),[t,dest],state;punctures,order=100,tol=big"1e-73")
    other = monodromy_data(e,dest,p.state)
    coordinates(x) = e isa Equation{6} ? x.pairs : x.invariants
    δ = coordinates(d) .- coordinates(other)
    println(e,"   local trace defect ",trace,"   isomonodromy ",
        Float64(maximum(abs,mid.(δ))),"   largest combined radius ",maximum(width,δ))
    @assert all(Nemo.contains_zero,δ) && maximum(width,δ) < 1e-30
end

for e in (PIII(1//5,1//3,1,-1),PV(1//8,-1//8,1//3,-1//2),PVI(1//8,-1//8,1//8,3//8))
    check_direct(e)
end
