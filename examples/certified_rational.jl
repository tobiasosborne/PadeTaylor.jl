# scripts/cap julia --project=lib/Painleve examples/certified_rational.jl
# A second oracle independent of propagation, including all 144 poles of PII(12).
using Painleve, PadeTaylor
import Nemo
setprecision(BigFloat,256)

function check_rational(n)
    F = rational_pii(n)
    K = Nemo.AcbField(320)
    ring,_ = Nemo.polynomial_ring(K,"z")
    P,Q = ring(numerator(F.value)),ring(denominator(F.value))
    boxes = [Painleve._to_box(p.position) for p in rational_poles(F)]
    M = maximum(p->max(abs(real(p)).hi,abs(imag(p)).hi),boxes)
    R = ceil(Float64,M+1//4)
    A = pii_rational(n)
    box = Box(-R,R,-R,R)
    @assert iscovered(cover!(A,box;maxcharts=8000))
    ps = [p for p in poles(A) if p.location in box]
    @assert length(ps)==length(boxes)==n^2
    roots = [argmin(v->abs(midpoint(v)-p.location),boxes) for p in ps]
    @assert length(unique(roots))==length(ps)
    d = map(ps,roots) do p,r
        (abs(Painleve._CB(p.location)-r)/Ball{BigFloat}(p.error)).hi
    end
    println("PII(",n,")  ",length(A)," charts, ",length(ps),
        " poles, max proved/stated ",Float64(maximum(d),RoundUp)," at ",ps[argmax(d)].location)
    grid = vec([complex(x,y) for x in range(-R,R;length=81),y in range(-R,R;length=89)])
    append!(grid,[center(c) for c in A if c.domain isa Disc && center(c) in box])
    e = map(grid) do z
        u = A(z)
        b = Painleve._to_box.(Nemo.evaluate.((P,Q),K(z)))
        y = isfinite(u) ? Painleve._CB(u) : Painleve._CB.(homogeneous(A,z))
        (chordal(y,b,Ball{BigFloat}(A.scale))/Ball{BigFloat}(chordal_error_at(A,z))).hi
    end
    println(length(e)," reads, max proved/stated ",Float64(maximum(e),RoundUp)," at ",grid[argmax(e)])
    @assert max(maximum(d),maximum(e))<=1
end
check_rational(6)
check_rational(12)
