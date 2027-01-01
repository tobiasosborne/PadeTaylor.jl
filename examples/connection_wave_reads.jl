# scripts/cap julia --project=lib/Painleve examples/connection_wave_reads.jl
using Painleve, PadeTaylor
import Nemo
width(x) = Float64(Nemo.radius(real(x))+Nemo.radius(imag(x)),RoundUp)
mid(x) = complex(BigFloat(real(x)),BigFloat(imag(x)))

# An independent ODE continuation outwards, then read the shears
# locally at the distant end, without using the origin or its data.
function compare_shears(e,state)
    x = big"48.0"
    s = big.(complex.(state))
    d = stokes(e,0,s)
    r = liftpath(ODE(e),[zero(x),-x],s;punctures=(2im,),order=112,tol=big"1e-64")
    m = wave_stokes(e,Germ(complex(-x),r.state))
    δ = m .- d
    println(e,"    |Δs| = ",Float64(maximum(abs,mid.(δ))),
            "    combined radius ",maximum(width,δ))
    @assert all(Nemo.contains_zero,δ) && maximum(width,δ)<1e-30
end

function compare_iv()
    e = PIV(1//4,-1//8)
    p,q = 1//8+im/32,1//12-im/64
    r = piv_wave_state(e,28,p,q;order=36)
    K = Nemo.AcbField(256)
    δ = maximum(Float64(abs(z-K(mid(z))),RoundUp) for z in (r.value,r.derivative))
    g = Germ(complex(-big"28.0"),(mid(r.value),mid(r.derivative));error=δ)
    d = piv_waves(e,g)
    difference = (d.plus-K(p),d.minus-K(q))
    println(e,"    |Δ(P,Q)| = ",Float64(maximum(abs,mid.(difference))),
            "    radius ",maximum(width,difference))
    @assert all(Nemo.contains_zero,difference) && maximum(width,difference)<1e-30
end

compare_shears(PI(),(0,0))
compare_shears(PII(0),(0.125+0.03125im,0.0625+0.015625im))
compare_iv()

# A generic PIV spectral datum. Recover the waves at −28 from it,
# then compare at −24 with a separate continuation of the input germ.
function compare_spectral_iv()
    e = PIV(1//16,-1//4)
    state = (big"0.6875",-big"0.625")
    data = monodromy_data(e,-1,state)
    waves = piv_waves(e,data;anchor=-1,order=36,tol=big"1e-33")
    f = piv_wave_state(e,24,waves;order=36)
    ref = liftpath(ODE(e),BigFloat[-1,-24],state;punctures=(im,),order=116,tol=big"1e-60")
    K = Nemo.AcbField(256)
    δ = (f.value,f.derivative) .- K.(ref.state)
    println(e,"    spectral waves at −24, |Δg| = ",Float64(maximum(abs,mid.(δ))),
            "    radius ",maximum(width,δ))
    @assert all(Nemo.contains_zero,δ) && maximum(width,δ)<1e-30
end
compare_spectral_iv()
