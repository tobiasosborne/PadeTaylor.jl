# scripts/cap julia --project=lib/Painleve examples/connection_wave_chart.jl
using Painleve, PadeTaylor
import Nemo

function check_wave_chart(e,data,anchor,distant,oracle)
    eq = ODE(e)
    m = WaveTail(e,data)
    c = makechart(m,eq,anchor;tol=big"1e-30",germ_tol=big"1e-32")
    g = germ_at(eq,c,anchor)
    A = Atlas(eq,g;tol=big"1e-24",germ_tol=big"1e-34",kernel=PadeKernel(30,30),scale=one(BigFloat))
    glue!(A,c)
    @assert owner(A,distant)==2 && 0 ∉ c && distant ∈ germ_domain(c)
    @assert all(d->d.matches,defects(A))
    δ = enclosure(c,distant)-oracle.value
    println(e,"   |z| = ",abs(distant),"    combined |Δ| ",Float64(abs(δ)),
        "    chart radius ",Float64(error_at(c,distant)))
    @assert Nemo.contains_zero(δ) && abs(δ)<1e-30
    @assert isfinite(A(distant))
end

for e in (PI(),PII(1//10))
    s = stokes(e,0,(1//12,1//11))
    test = e isa Equation{1} ? pi_wave_state(10^6,pi_waves(s);order=56) :
                               pii_wave_state(e,10^6,pii_waves(s);order=56)
    check_wave_chart(e,s,-48,-10^6,test)
end
u,v = 1//4,im//2
for (e,f,k) in ((PIII(0,0,-1//4,1//4),piii_wave_state,1),
                (PIV(1//6,-1//8),piv_wave_state,-1),
                (PV(1//8,-1//4,1//7,-2),pv_wave_state,1))
    w = (;plus=u,minus=v,ray=0,orientation=1,branch=0)
    check_wave_chart(e,w,4096k,k*10^6,f(e,10^6,u,v;order=56))
end
