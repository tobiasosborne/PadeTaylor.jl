# scripts/cap julia --project=lib/Painleve examples/connection_pi_certificate.jl
# The independent proof, including the off-axis pole count, is
# generated and checked by scripts/validated/prove-painleve-box.
using Painleve, PadeTaylor

function compare_certified_pi()
    z = big"0.7"
    g = Germ(zero(z),(big"100.0",-one(z)/200))
    A = Atlas(ODE(PI()),g;tol=big"1e-33",germ_tol=big"1e-40",kernel=PadeKernel(30,30),scale=big"100.0")
    report=cover!(A,Segment(g.z,z);tasks=1)
    @assert iscovered(report)
    ps = sort!([p for p in poles(A) if 0<=real(p.location)<=z && abs(imag(p.location))<=1e-4];
               by=p->real(p.location))
    @assert length(ps)==3 && all(p->p.multiplicity==2,ps)
    for (p,k) in zip(ps,(19,58,97))
        println("Double pole ",p.location,"    radius ",Float64(p.error))
        @assert abs(10p.location-k//16)<3//100
    end
    v = first(germ_at(A,z).state)
    d = abs(v-big"126.715698421875219238960879139605")
    println(length(A)," charts   u(0.7) = ",v,"    |Δ from Lean centre| = ",Float64(d))
    @assert d<big"1e-30"
end
setprecision(compare_certified_pi,BigFloat,256)
