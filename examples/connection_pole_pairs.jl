# scripts/cap julia --project=lib/Painleve examples/connection_pole_pairs.jl
using Painleve, PadeTaylor
function check_pair(e)
    g = Germ(BigFloat(2),(big"1e8",zero(BigFloat)))
    eq = ODE(e)
    A = Atlas(eq,g;maker=PoleDisc(branch=:pair),scale=one(BigFloat))
    ps = sort!(poles(A);by=p->real(p.location))
    @assert length(ps)==2
    for p in ps
        println(e,"    ",Float64(real(p.location)),"    residue ",Float64(real(p.residue)),
                "    radius ",Float64(p.error))
        @assert p.error < 1e-40 && abs(imag(p.location))<=p.error
        @assert 0 in reciprocal_enclosure(first(A),ball(p.location,p.error))
        # Recover each pole a second time in a single-residue chart.
        z = real(p.location)+big"1e-6"
        h = germ_at(eq,first(A),z)
        c = makechart(PoleDisc(),eq,h)
        q = only(singularities(c))
        @assert abs(p.location-q.location) <= p.error+q.error
        @assert q.error < 1e-30
    end
end
for e in (PV(1//10^8,1,1,-2),PVI(1//10^8,1,1,-2))
    check_pair(e)
end
