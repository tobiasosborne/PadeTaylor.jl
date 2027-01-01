# scripts/cap julia --project=lib/Painleve examples/connection_its_kapaev.jl
using Painleve, PadeTaylor
import Nemo
mid(x) = complex(BigFloat(real(x)),BigFloat(imag(x)))

# Seed only with the parabolic cylinder term. Cross any double zeros
# of q by integrating the regular square-root equation instead.
function compare_its(a,κ)
    K = Nemo.AcbField(768)
    x = big"15.0"
    p = K((1//2-a)/2)
    pref = sqrt(K(κ))*exp(-p*log(K(2))-K(x)^2/2)
    y = real(mid(pref*Nemo.hypergeometric_u(p,K(1//2),K(x)^2)))
    v = -x*y-2x*real(mid(pref*p*Nemo.hypergeometric_u(p+1,K(3//2),K(x)^2)))
    eq = ODE((z,r,w)->(z^2-2a)*r+2z*r^3+3r^5/4;order=2)
    u,w = real.(liftpath(eq,[x,zero(x)],(y,v);punctures=(im,),order=156,tol=big"1e-139").state)
    e = PIV(2a,0)
    data = stokes(e,0,(u^2,2u*w))
    f = its_kapaev(e,data)
    println("a = ",a,"   |Δκ| = ",Float64(abs(BigFloat(f.κ)-κ)),
        "   radius ",Float64(Nemo.radius(f.κ),RoundUp))
    @assert Nemo.contains_zero(f.κ-Nemo.ArbField(256)(κ))
    # Compare the leading wave on the negative axis. Its first omitted
    # term is O(1/x). The parameter enclosures do not include that term.
    setprecision(BigFloat,256) do
        h = (BigFloat(u),BigFloat(w))
        for t in (big"12.0",big"24.0")
            r,dr = liftpath(eq,[zero(t),-t],h;punctures=(im,),order=116,tol=big"1e-64").state
            φ = t^2/sqrt(big"3.0")-BigFloat(f.frequency)*log(2sqrt(big"3.0")*t^2)+BigFloat(f.phase)
            predicted = 2t/3+BigFloat(f.amplitude)*sin(φ)
            err = abs(predicted-r^2)
            println("    at ",Float64(-t),"   |Δq| = ",Float64(err))
            @assert t*err < 1
            if t==24
                y = piv_wave_state(e,t,f)
                δ = max(abs(mid(y.value)-r^2),abs(mid(y.derivative)-2r*dr))
                println("    full state   ",Float64(δ),"   radius ",Float64(Nemo.radius(real(y.derivative))))
                @assert δ < 1e-55 && Nemo.radius(real(y.derivative)) < 1e-55
                flush(stdout)
            end
        end
    end
end

setprecision(BigFloat,576) do
    for a in (0,1//4,-1//8)
        compare_its(a,1//10)
    end
end
