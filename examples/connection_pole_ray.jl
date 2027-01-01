# scripts/cap julia --project=lib/Painleve examples/connection_pole_ray.jl
using Painleve, PadeTaylor
import Nemo

# Compare to a real atlas built entirely from the other end.
function compare_poles()
    A = airy_edge(1;T=BigFloat,tol=big"1e-36",germ_tol=big"1e-54")
    z = -big"48.0"
    @assert iscovered(cover!(A,Segment(center(first(A)),z);tasks=1))
    s = stokes(PII(0),A,big"0.0";bits=320)
    p = pii_pole_parameters(s)
    r = pii_pole_ray(z,p.b,p.phase;bits=320)
    g = germ_at(A.problem,A[owner(A,z)],z)
    q,v = real.(g.state) # real on the axis; the error covers the imaginary part
    err = maximum(abs,g.error)
    R = Nemo.ArbField(320)
    y = Nemo.ball(R(q),R(err))
    dy = Nemo.ball(R(v),R(err))
    println("At −48   |Δ(1/q)| = ",Float64(abs(BigFloat(r.reciprocal)-1/q)),
        "   combined radius ",Float64(Nemo.radius(r.reciprocal-1/y)))
    @assert Nemo.contains_zero(r.reciprocal-1/y)
    @assert Nemo.contains_zero(r.derivative+dy/y^2)
    ps = sort!([a for a in poles(A;tasks=1) if z<real(a.location)<0];by=a -> real(a.location))
    for pole in ps[1:3]
        x = Nemo.ball(R(real(pole.location)),R(pole.error))
        w = pii_pole_ray(x,p.b,p.phase;bits=320)
        println("Pole ",Float64(x),"   1/q = ",w.reciprocal,"   derivative ",w.derivative)
        @assert Nemo.contains_zero(w.reciprocal)
        @assert Nemo.contains_zero(abs(w.derivative)-1)
    end
end
setprecision(compare_poles,BigFloat,320)
