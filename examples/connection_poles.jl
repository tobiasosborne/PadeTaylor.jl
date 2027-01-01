# scripts/cap julia --project=lib/Painleve examples/connection_poles.jl 2000
# Independent reads from the same outbound atlas. The local far read uses
# the reciprocal chart alone. A second check deforms back to zero.
using Painleve, PadeTaylor
import Nemo

function check_field(count=2000)
    e = PII(0)
    A = airy_edge(1;T=BigFloat,tol=big"1e-36",germ_tol=big"1e-54")
    left = -BigFloat((1.5π*(count+4))^(2/3))
    @assert iscovered(cover!(A,Segment(center(first(A)),left);tasks=1,maxcharts=10^6))
    ps = sort!([real(p.location) for p in poles(A;tasks=1) if left < real(p.location) < 0];rev=true)
    @assert length(ps)>count
    x = (ps[count]+ps[count+1])/2
    g = germ_at(A.problem,A[owner(A,x)],x)
    println(length(A)," charts, ",count," poles between 0 and ",Float64(x),
            "   far state error ",Float64(maximum(abs,g.error)))
    flush(stdout)
    s = stokes(e,A,big"0.0";bits=320)
    radius(b) = Float64(Nemo.radius(real(b))+Nemo.radius(imag(b)),RoundUp)
    mid(b) = complex(BigFloat(real(b)),BigFloat(imag(b)))
    if count >= 100
        # A quarter of a gap avoids both the pole and the turning point.
        z = (3ps[count]+ps[count+1])/4
        far = germ_at(A.problem,A[owner(A,z)],z)
        Δlocal = s .- pii_pole_stokes(far;bits=320)
        println("Local inverse at ",Float64(z),"   |Δs| = ",Float64(maximum(abs,mid.(Δlocal))),
                "   combined radius ",maximum(radius,Δlocal))
        @assert all(Nemo.contains_zero,Δlocal)
        @assert maximum(radius,Δlocal) < 1e-27
    end
    # Discard the outbound lineage. Use only its final germ and a different
    # Padé degree for the independent return leg.
    B = Atlas(ODE(e),g;tol=big"1e-23",germ_tol=big"1e-51",scale=big"1.0",kernel=PadeKernel(50,50))
    @assert iscovered(cover!(B,Segment(x,big"0.0");tasks=1,maxcharts=10^6))
    t = stokes(e,B,big"0.0";bits=320)
    Δ = s .- t
    println(length(B)," return charts   |Δs| = ", Float64(maximum(abs,mid.(Δ))),
            "   combined radius ",maximum(radius,Δ))
    @assert all(Nemo.contains_zero,Δ)
    @assert maximum(radius,Δ) < 1e-15
end
setprecision(BigFloat,320) do
    check_field(isempty(ARGS) ? 2000 : parse(Int,first(ARGS)))
end
