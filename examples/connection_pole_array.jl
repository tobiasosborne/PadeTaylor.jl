# scripts/cap julia --project=lib/Painleve examples/connection_pole_array.jl
using Painleve, PadeTaylor
import Nemo

# Two entrances into each pole chart, starting with the multipliers
# of a complex germ and taking different transverse paths.
function check_arrays()
    e = PII(1//7)
    s = stokes(e,0,(1//12+im//32,1//11-im//40))
    for (n,sign,ray) in ((1000,1,0),(1001,-1,0),(10000,1,1))
        c = pii_array_chart(e,s,n;sign,ray)
        d = pii_array_chart(e,s,n;sign,ray,offset=7//2,steps=68,order=56)
        p,q = only(singularities(c)),only(singularities(d))
        gap = abs(p.location-q.location)
        println("cell ",n,"   ray ",ray,"    z = ",ComplexF64(p.location),
            "    residue ",Int(real(p.residue)),"    |Δ| = ",Float64(gap),
            "    combined radius ",Float64(p.error+q.error))
        @assert p.residue==q.residue==sign*(-1)^n
        @assert gap <= p.error+q.error < big"1e-30"
        @assert 0 in reciprocal_enclosure(c,ball(p.location,p.error))
    end
end
setprecision(check_arrays,BigFloat,256)
