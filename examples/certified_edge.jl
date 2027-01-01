# scripts/cap julia --project=lib/Spectra examples/certified_edge.jl
# Add --curves to reconstruct all 194 atlases as in examples/airy_edge.jl,
# or supply a text file of saved rows "index value stated_error".
using PadeTaylor, Painleve, Spectra
using Arblib: Arb
using Distributed
const N = Painleve.Nemo
setprecision(BigFloat,320)
const E = -8.0+0.07  # same binary64 energy used by the determinant comparison
const count_poles = 1000

function curve_reads()
    isempty(ARGS) && return nothing
    if first(ARGS)=="--curves"
        addprocs(Threads.nthreads();exeflags=["--threads=1","--gcthreads=1","--heap-size-hint=1G"])
        Distributed.remotecall_eval(Main,workers(),quote
            using PadeTaylor, Painleve
            setprecision(BigFloat,320)
        end)
        curves = airy_edge_curves(-8.0,8.0,count_poles;map=pmap)
        return [(c(big(E)),error_at(c,big(E))) for c in curves]
    end
    return map(enumerate(readlines(first(ARGS)))) do (k,row)
        j,v,d = split(row)
        @assert parse(Int,j)==k
        (parse(BigFloat,v),parse(BigFloat,d))
    end
end

function check_edge(curves)
    K = N.AcbField(256)
    k = sqrt(1+exp(K(E)))
    b,phase = pii_pole_parameters((-k,k,K(0)))
    band = PIIPoleBand(b,phase;start=55,order=84)
    far = pii_pole_boxes(19:count_poles,band)
    println("Phase chart ready, first cell ",first(far).index,"   radius ",Float64(N.radius(first(far).position)))
    flush(stdout)
    A = airy_edge(E;T=BigFloat)
    from = real(center(first(A)))
    report = cover!(A,Segment(from,BigFloat(-283));maxcharts=10000,tasks=1)
    @assert iscovered(report)
    ps = sort!([p for p in poles(A;tasks=1) if abs(imag(p.location))<=p.error];by=p->-real(p.location))
    @assert length(ps)>=count_poles
    # Anchor the Fourier cell numbers to the global spectral index. For
    # cells 1 through 18 use interval inertia at both ends of a tiny box.
    positions = [Painleve._to_box(p.position) for p in far]
    head = setprecision(Arb,320) do
        map(1:19) do j
            x = real(ps[j].location)
            n = ceil(Int,1.15sqrt(abs(x))*(26-x)/2)+110
            p = BigFloat(airy_crossing(E,x;rule=AiryRule(n),span=26-x,steps=2))
            r = j==19 ? big"1e-46" : min(ps[j].error/64,big"1e-47")
            root = enclose_crossing(E,p;radius=r,n,endpoint=26)
            @assert root.level==j
            root.interval
        end
    end
    @assert first(positions).lo>last(head).lo && first(positions).hi<last(head).hi
    roots = [head[1:end-1];positions]
    flush(stdout)
    println("E = ",E,"   ",length(A)," charts, level 19 identified by both proofs")
    pole_ratios = map(1:count_poles) do j
        p = ps[j]
        (abs(Painleve._CB(p.location)-roots[j])/Ball(p.error)).hi
    end
    read_ratios = map(19:count_poles) do j
        x = midpoint(roots[j])+big"0.03"
        r = Painleve._to_box(pii_pole_ray(x,band).reciprocal)
        (chordal(Painleve._CB(A(x)),(one(r),r),Ball(A.scale))/Ball(chordal_error_at(A,x))).hi
    end
    println("Direct atlas   ",length(read_ratios)," reads, max proved/stated ",Float64(maximum(read_ratios),RoundUp),
        "   ",length(pole_ratios)," poles, max proved/stated ",Float64(maximum(pole_ratios),RoundUp),
        " at j=",argmax(pole_ratios))
    if !isnothing(curves)
        @assert length(curves)==count_poles
        check_curves(curves,roots)
    end
    @assert max(maximum(read_ratios),maximum(pole_ratios))<=1
    return roots
end
function check_curves(curves,roots)
    ratios = [(abs(roots[j]-Ball(v))/Ball(d)).hi for (j,(v,d)) in enumerate(curves)]
    sample = 1:20:count_poles
    println("Chebyshev curves   sample of 50, max proved/stated ",Float64(maximum(ratios[sample]),RoundUp),
            "   all ",length(ratios),", max proved/stated ",Float64(maximum(ratios),RoundUp)," at j=",argmax(ratios))
    @assert maximum(ratios)<=1
end
if abspath(PROGRAM_FILE)==@__FILE__
    check_edge(curve_reads())
end
