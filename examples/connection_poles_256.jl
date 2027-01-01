# scripts/cap julia --project=lib/Painleve examples/connection_poles_256.jl
# The outbound Padé chain sees only the germ at zero. Independently
# bound 2000 poles using the reciprocal chart at the opposite end.
using Painleve, PadeTaylor
import Nemo

function check_field(count=2136)
    e = PII(0)
    κ = sqrt(1+exp(one(BigFloat)))
    f = inverse_monodromy(e,0,(-κ,κ,0);tol=big"1e-46")
    # Real initial data by the Airy symmetry
    g0 = Germ(zero(BigFloat),real.(f.state);error=f.error)
    A = Atlas(ODE(e),g0;tol=big"1e-24",germ_tol=big"1e-42",scale=one(BigFloat),kernel=PadeKernel(30,30))
    left = -BigFloat((1.5π*(count+4))^(2/3))
    report = cover!(A,Segment(center(first(A)),left);tasks=1,maxcharts=10^6)
    flush(stdout)
    @assert iscovered(report)
    poles_A = sort!([p for p in poles(A;tasks=1) if left < real(p.location) < 0];
                    by=p->real(p.location),rev=true)
    ps = [real(p.location) for p in poles_A]
    @assert length(ps)>count
    x = (ps[count]+ps[count+1])/2
    g = germ_at(A.problem,A[owner(A,x)],x)
    println(length(A)," charts, ",count," poles between 0 and ",Float64(x),
            "   far state error ",Float64(maximum(abs,g.error)))
    flush(stdout)
    s = stokes(e,A,big"0.0";bits=256)
    radius(b) = Float64(Nemo.radius(real(b))+Nemo.radius(imag(b)),RoundUp)
    mid(b) = complex(BigFloat(real(b)),BigFloat(imag(b)))
    if count >= 100
        # A quarter of a gap avoids both the pole and the turning point.
        z = (3ps[count]+ps[count+1])/4
        far = germ_at(A.problem,A[owner(A,z)],z)
        Δlocal = s .- pii_pole_stokes(far;bits=256)
        println("Local inverse at ",Float64(z),"   |Δs| = ",Float64(maximum(abs,mid.(Δlocal))),
                "   combined radius ",maximum(radius,Δlocal))
        @assert all(Nemo.contains_zero,Δlocal)
        @assert maximum(radius,Δlocal) < 1e-30
    end
    R,K = Nemo.ArbField(256),Nemo.AcbField(256)
    a = K(sqrt(1+exp(R(1))))
    p = pii_pole_parameters((-a,a,K(0)))
    boxes = pii_pole_boxes(128:2127,p.b,p.phase)
    lo = argmin(abs.(ps .- BigFloat(first(boxes).position)))
    matched = poles_A[lo:lo+length(boxes)-1]
    Δ = [abs(pole.location-BigFloat(b.position)) for (b,pole) in zip(boxes,matched)]
    ratio = maximum(d/pole.error for (d,pole) in zip(Δ,matched))
    radius_max = maximum(b->Float64(Nemo.radius(b.position),RoundUp),boxes)
    println(length(boxes)," pole boxes, maximum radius ",radius_max,
        "   |Δz| ≤ ",Float64(maximum(Δ)),"   max |Δz|/reported = ",Float64(ratio))
    @assert radius_max < 1e-60 && maximum(Δ) < big"1e-30"
    @assert all(Nemo.contains_zero(Nemo.ball(R(real(pole.location)),R(pole.error))-b.position)
                for (pole,b) in zip(matched,boxes))
    @assert all(b.position>c.position for (b,c) in zip(boxes,Iterators.drop(boxes,1)))
    for b in (first(boxes),last(boxes))
        r = pii_pole_ray(b.position,p.b,p.phase;order=40)
        @assert Nemo.contains_zero(r.reciprocal) && Nemo.contains_zero(r.derivative-b.residue)
    end
end
setprecision(check_field,BigFloat,256)
