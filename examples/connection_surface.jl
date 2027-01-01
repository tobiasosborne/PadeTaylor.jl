# scripts/cap julia --project=lib/Painleve examples/connection_surface.jl
using Painleve, PadeTaylor
import Nemo
width(x) = Float64(Nemo.radius(real(x))+Nemo.radius(imag(x)),RoundUp)
mid(x) = complex(BigFloat(real(x)),BigFloat(imag(x)))

function check_join(C,inner,outer)
    ds = seams(C)
    ratio = maximum(d->d.defect/d.error,ds)
    println("  ",length(ds)," seam samples, max chordal distance ",
            Float64(maximum(d->d.defect,ds)),", defect/stated ",Float64(ratio))
    δ = inner .- outer
    println("  independent spectral reads, max difference ",Float64(maximum(abs,mid.(δ))),
            ", max combined radius ",maximum(width,δ))
    flush(stdout)
    @assert ratio <= 1 && maximum(d->d.defect,ds) < 1e-30
    @assert all(Nemo.contains_zero,δ) && maximum(width,δ) < 1e-30
end

const bulk = (;tol=big"1e-36",germ_tol=big"1e-48",kernel=PadeKernel(34,34))
function check_log(e)
    # The parameters, germ and inner boundary of piii_pv_surface.jl.
    x = big(0.125+0.25im)
    state = big.((0.75+0.5im,0.25-0.375im))
    eq = ODE(incoordinate(e,Exponential()))
    t = big"0.5"
    u,v = liftpath(eq,[x,log(t)],state;punctures=(),order=112,tol=big"1e-68").state
    data = monodromy_data(e,t,(u,v/t))
    A = Atlas(eq,Germ(x,state);scale=one(t),bulk...)
    h = 2big(π)
    @assert iscovered(cover!(A,Box(-one(t),one(t)/4,-h,h)))
    C = connect_surface(A,e,data;halfwidth=h,tol=big"1e-40")
    println(e,"   ",length(A)," + ",length(C.ends.bridge)," charts, q(1e-150) one turn on = ",
            ComplexF64(C(big"1e-150";turns=1)))
    inner = monodromy_data(e,C,3//8)
    outer = monodromy_data(e,C,t)
    check_join(C,inner.invariants,outer.invariants)
end

function check_modular()
    # The generic PVI datum of connection_critical.jl. Two sheets,
    # both finite cusps and both banks at infinity on each sheet.
    a,b,c,d = (complex(13,3)//64,21//64,17//64,13//16)
    θ = (a,b,c,d)
    e = PVI((d-1)^2/2,-a^2/2,c^2/2,(1-b^2)/2)
    q,v = complex(big"53.0",big"13.0")/64,complex(big"35.0",-big"11.0")/64
    t = big"0.5"
    data = monodromy_data(e,t,(q,v);theta=θ)
    words = (SheetWord(),SheetWord((1,)))
    S = pvi_surface(e,t,(q,v);words,T=BigFloat,bulk...)
    C = connect_surface(S,data;words,radius=1//4,tol=big"1e-39")
    println(S," + ",sum(b->length(b.bridge),values(C.ends))," charts")
    for z in (big"1e-60",1-big"1e-60",big"1e60"+im,big"1e60"-im)
        println("  q = ",ComplexF64(C(z;sheet=words[2]))," on the second sheet")
    end
    inner = monodromy_data(e,C,1//4;theta=θ)
    outer = monodromy_data(e,C,t;theta=θ)
    check_join(C,inner.pairs,outer.pairs)
end

check_log(PIII(0.25+0.5im,-0.75+0.125im,0.75+0.5im,-1+0.25im))
check_log(PV(0.5+0.125im,-0.25+0.25im,0.625-0.375im,-0.5+0.25im))
check_modular()
