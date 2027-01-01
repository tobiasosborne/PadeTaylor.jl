# scripts/cap julia --project=lib/Painleve examples/certified_atlas.jl
# Optional arguments select cases, e.g. "PI HM".
using PadeTaylor, Painleve
import Nemo

# The two vanishing PI multipliers fix the tritronquée. Reflect z
# for its sign convention. PII(0) has the Airy triple (−k,k,0).
function spectral_seed(name,bits)
    if name=="PI"
        a = inverse_monodromy(PI(),0,(0,0);seed=(-.18755,.30491),bits,tol=big"1e-54")
        return Germ(a.z,(a.state[1],-a.state[2]);error=a.error)
    end
    K = Nemo.AcbField(bits)
    k = name=="HM" ? one(K) : sqrt(1+exp(K(-8.0+0.07)))
    return inverse_monodromy(PII(0),0,(-k,0);seed=(.36706,-.29537),bits,tol=big"1e-54")
end

function certify_box(name,A,g,limits;order=96,digits=58)
    x,y,a,b = limits
    box = Box(limits...)
    B = Atlas(A.problem,g;maker=CertifiedContinuation(;order,digits),tol=big"1e-17",scale=big"1.0")
    for F in (A,B)
        report = cover!(F,box;maxcharts=25000)
        println(name,"  ",typeof(F.maker).name.name,"  ",length(F)," charts  ",report.reason)
        flush(stdout)
        @assert iscovered(report)
    end
    # Visit a mesh and the interior chart centres of the ordinary atlas.
    grid = vec([complex(u,v) for u in range(x,y;length=31), v in range(a,b;length=29)])
    append!(grid,[center(c) for c in A if c.domain isa Disc && center(c) in box])
    reads = [certified_discrepancy(A,B,z) for z in grid]
    r = argmax(d->d.ratio.hi,reads)
    println(name,"  ",length(reads)," reads   max proved/stated ",Float64(r.ratio.hi,RoundUp),
        " at ",r.z,"   discrepancy ",Float64(r.error.hi,RoundUp))
    ps,qs = map(F->[p for p in poles(F) if p.location in box],(A,B))
    @assert length(ps)==length(qs)>0
    pairs = [argmin(q->abs(p.location-q.location),qs) for p in ps]
    @assert length(unique(pairs))==length(ps)
    d = argmax(x->x.ratio.hi,certified_discrepancy.(ps,pairs))
    println(name,"  ",length(ps)," poles   max proved/stated ",Float64(d.ratio.hi,RoundUp),
        " at ",d.z,"   discrepancy ",Float64(d.error.hi,RoundUp))
    flush(stdout)
    @assert r.ratio.hi<=1 && d.ratio.hi<=1
end

function check_box(name)
    if name=="rational"
        # n=0 mod 3 gives q(0)=q′(0)=0 by the Yablonskii–Vorob'ev powers.
        n = 6
        g = Germ(Complex{BigFloat}(0),(zero(Complex{BigFloat}),zero(Complex{BigFloat})))
        certify_box(name,pii_rational(n),g,(-6.,6.,-6.,6.);order=156,digits=72)
    else
        g = spectral_seed(name,320)
        if name=="PI"
            certify_box(name,pi_tritronquee(),g,(-3.,.5,-1.,1.))
        elseif name=="HM"
            certify_box(name,hastings_mcleod(),g,(-2.5,1.,-3.2,3.2))
        elseif name=="edge"
            certify_box(name,airy_edge(-8.0+0.07),g,(-6.,0.,-.25,.25);order=108,digits=70)
        end
    end
end
setprecision(BigFloat,384) do
    for name in (isempty(ARGS) ? ("PI","HM","rational","edge") : ARGS)
        check_box(name)
    end
end
