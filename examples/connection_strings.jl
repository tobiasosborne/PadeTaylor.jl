# scripts/cap julia --project=lib/Painleve examples/connection_strings.jl
using Painleve, PadeTaylor
function check_string(e,orders)
    w = (;plus=1//4, minus=1//4+im//16,ray=0,orientation=1,branch=0)
    c = pole_array_chart(WaveTail(e,w;order=36),1000;steps=72)
    ps = singularities(c)
    @assert Tuple(p.multiplicity for p in ps)==orders
    for p in ps
        println(e,"   pole ",ComplexF64(p.location),"   residue ",ComplexF64(p.residue),
            "   location radius ",Float64(p.error))
        @assert 0 in reciprocal_enclosure(c,ball(p.location,p.error))
        @assert p.error < 1e-30
    end
    if length(ps)==2
        a,b = ps
        @assert abs(a.location-b.location)>a.error+b.error
        @assert abs(a.residue/a.location+b.residue/b.location)<big"1e-25"
    end
    flush(stdout)
end
check_string(PI(),(2,))
check_string(PIII(0,0,-1//4,1//4),(1,))
check_string(PIV(1//6,-1//8),(1,))
check_string(PV(0,-1//4,1//7,-2),(2,))
check_string(PV(1//8,-1//4,1//7,-2),(1,1))
