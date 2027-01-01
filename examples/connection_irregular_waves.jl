# scripts/cap julia --project=lib/Painleve examples/connection_irregular_waves.jl
using Painleve, PadeTaylor
import Nemo
mid(x) = complex(BigFloat(real(x)),BigFloat(imag(x)))
width(x) = Float64(Nemo.radius(real(x))+Nemo.radius(imag(x)),RoundUp)

function compare(e,f,r;tol=1e-40)
    s = liftpath(ODE(e),[mid(f.z),mid(r.z)],(mid(f.value),mid(f.derivative));
                 punctures=(0,),order=112,tol=big"1e-66")
    δ = maximum(abs,s.state .- (mid(r.value),mid(r.derivative)))
    err = maximum(width,(f.value,f.derivative,r.value,r.derivative))
    println(e,"    |Δg| = ",Float64(δ),"   largest state radius ",err)
    @assert δ < tol && err < tol
end

e = PV(1//8,-1//8,1//3,-1//2)
for (u,v) in ((1//8+im/32,1//12-im/64),(1//4,1//4))
    compare(e,pv_wave_state(e,256,u,v),pv_wave_state(e,250,u,v))
end

iii = PIII(1//10,-1//12,-1//4,1//4)
for (u,v) in ((1//8+im/32,1//12-im/64),(1//6,1//6))
    compare(iii,piii_wave_state(iii,256,u,v),piii_wave_state(iii,250,u,v))
end

# Move off the central ray. Each independent ODE comparison uses
# the physical coordinate and both physical state components.
function off_axis(e,f,t)
    p,q = 1//8+im/32,1//12-im/64
    a = f(e,t,p,q;order=26)
    b = f(e,t+im/64,p,q;order=26)
    z = e isa Equation{4} ? (-t,-t-im/64) : (mid(a.z),mid(b.z))
    s = liftpath(ODE(e),complex.(big.([z...])),(mid(a.value),mid(a.derivative));
                 punctures=(0,),order=100,tol=big"1e-68")
    δ = Float64(maximum(abs,s.state .- (mid(b.value),mid(b.derivative))))
    println(e,"   off-axis |Δg| = ",δ)
    @assert δ < 1e-30
end

off_axis(iii,piii_wave_state,256)
off_axis(PIV(1//16,-1//4),piv_wave_state,24)
off_axis(e,pv_wave_state,256)

# Reverse ω. PIII gains a sign on α and β under z ↦ −z, PV on γ.
# The wave coefficients themselves are unchanged.
for (e1,e2,f) in ((iii,PIII(-1//10,1//12,-1//4,1//4),piii_wave_state),
                  (e,PV(1//8,-1//8,-1//3,-1//2),pv_wave_state))
    a = f(e1,256,1//8,1//9;orientation=-1,order=16)
    b = f(e2,256,1//8,1//9;order=16)
    @assert Nemo.contains_zero(a.z+b.z) && Nemo.contains_zero(a.value-b.value)
    @assert Nemo.contains_zero(a.derivative+b.derivative)
end

# PIV derivatives are invariant under the simultaneous rotation
# of value and argument. Compare at adjacent points on every ray.
iv = PIV(1//16,-1//4)
for ray in 0:3
    a = piv_wave_state(iv,24,1//8,1//12;ray,order=26)
    b = piv_wave_state(iv,24+1//16,1//8,1//12;ray,order=26)
    compare(iv,a,b;tol=1e-30)
end
