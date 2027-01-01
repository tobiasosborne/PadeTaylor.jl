# scripts/cap julia --project=lib/Painleve examples/connection_sections.jl
# Direct spectral check of the asymptotic section laws. The omitted
# terms decay with t. The Arb radii measure the numerical error alone.
using Painleve
import Nemo

function section_error(t,φ,third,bits)
    K = Nemo.AcbField(bits)
    i = K(im)
    L = Painleve._legendre_lattice(φ,bits)
    X = t*L.λ
    πi = Painleve._pi(X)*i
    D = K(1//4,-1//8)
    if third
        e = PIII(1//2,-1//3,4,-4)
        θ₀,θ = K(1//12),K(9//8)
        d = Painleve._third_zero(X/8,2-4L.A-4D/X,θ₀,θ;bits)
        T = piii_boutroux(e,d,φ;bits)
        σ = sign(φ)
        a,b = i*(σ*L.a/2-L.b),i*L.a/2
        Ja,Jb = 2i*(σ*L.Ea-2L.Eb),2i*L.Ea
        H = (exp(i*X*Jb/16+i*D*b/8+πi*(θ₀-θ+2)/2),
             exp(πi-i*X*Ja/16-i*D*a/8))
    else
        e = PV(1//8,-1//8,1//3,-1//2)
        d = Painleve._stokes(e,X,K(-1),-sqrt(L.A+D/X+4/X^2);bits,degree=cld(bits,2))
        T = pv_boutroux(e,d,φ;bits)
        H = (exp(-X*L.Ea/4-L.a*D/8-πi*T.θ),
             exp(X*L.Eb/4+L.b*D/8-πi*T.θ/2))
    end
    r = T.coordinates./H .- 1
    Δ = map(x->Float64(abs(x),RoundUp),r)
    radius = Float64(maximum(x->Nemo.radius(real(x))+Nemo.radius(imag(x)),r),RoundUp)
    return (;third,φ,t,bits,Δ,radius)
end

function check_sections()
    cases = [(t,φ,third,bits) for (third,ts) in
        ((true,((32,256),(64,256),(96,256))),(false,((25,384),(50,640),(75,896))))
        for φ in (1//2,-1//2) for (t,bits) in ts]
    results = Vector{Any}(undef,length(cases))
    Threads.@threads for j in eachindex(cases)
        results[j] = section_error(cases[j]...)
    end
    for (;third,φ,t,bits,Δ,radius) in results
        println(third ? "PIII" : "PV", "   φ = ",φ,"   t = ",t,"   ",bits,
            " bits   relative differences ",Δ,"   numerical radius ≤ ",radius)
        @assert maximum(Δ)*t < (third ? 1.2 : 4.5)
        @assert radius < 1e-30
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && check_sections()
