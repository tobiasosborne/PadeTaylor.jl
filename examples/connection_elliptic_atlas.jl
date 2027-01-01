# scripts/cap julia --project=lib/Painleve examples/connection_elliptic_atlas.jl
using PadeTaylor, Painleve
import Nemo
setprecision(BigFloat,256)

# Predict a distant pole. Enter on one side, cross it by a certified
# continuation, and read the other side independently from the shears.
function traverse(n,φ,α=0)
    K = Nemo.AcbField(256)
    λ = exp(K(im)*φ)
    s = (-K(1//2),K(1//2),8K(im)*sinpi(K(α))/3)
    L = n==1 ? pi_boutroux((im,im,0,0,im),φ) : pii_boutroux(PII(α),s,φ)
    t = big(10)^(n==1 ? 37 : 39)
    p = n==1 ? pi_boutroux_pole(L,t) : pii_boutroux_pole(L,t)
    start = Painleve._mid(p.time+K(13//20)/λ)
    F = n==1 ? pi_boutroux_atlas(start,L) : pii_boutroux_atlas(start,L)
    A = F.atlas
    endpoint = complex(-big"1.3")
    report = cover!(A,Segment(zero(endpoint),endpoint);maxcharts=80,tasks=1)
    println("PI",n==1 ? "" : "I(α=$α)","   ",length(A)," charts, ",report.reason)
    @assert iscovered(report)
    q = only(poles(A))
    d = (p.position-F.centre)/F.step
    e = abs(K(q.location)-d)
    println("Pole at ",p.position)
    println("Local discrepancy ",Float64(e,RoundUp),"   propagated radius ",Float64(q.error,RoundUp),
        "  physical radius ",Float64(abs(F.step)*q.error,RoundUp))
    @assert q.multiplicity==p.multiplicity
    @assert e<q.error
    n==2 && @assert q.residue==p.residue
    x = (F.centre+endpoint*F.step)/λ
    y = n==1 ? pi_boutroux_state(4exp(5log(x)/4)/5,L) : pii_boutroux_state(2x*sqrt(x)/3,L)
    Y = Painleve._to_box(y.value/F.factor)
    Z = enclosure(A[owner(A,endpoint)],endpoint)
    println("Across the pole, scaled difference ",Float64(abs(Y-Z).hi,RoundUp))
    @assert 0 in Y-Z
    flush(stdout)
end
traverse(1,1//8)
traverse(2,5*Painleve._pi(Nemo.AcbField(256)(0))/6)
traverse(2,-3*Painleve._pi(Nemo.AcbField(256)(0))/4)
traverse(2,5*Painleve._pi(Nemo.AcbField(256)(0))/6,1//5)
