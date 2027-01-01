# scripts/cap julia --project=lib/Painleve examples/connection_rotated.jl
using Painleve, PadeTaylor

# The rotated solution is q(i z). The positive marking is reached
# independently in the original equation. Its wave ray goes down the
# imaginary axis, where both the origin chart and the distant read
# must include the factor i on the derivative.
function rotated(e,r,state)
    u,v = liftpath(ODE(e),big.(complex.([1,im])),big.(complex.(state));
                   punctures=(0,),order=128,tol=big"1e-66").state
    d = monodromy_data(r,1,(u,im*v))
    R = connection_ray(r,d)
    @assert R.direction == -im
    h = germ_at(R,1)
    δ = maximum(abs,h.state .- (state[1],im*state[2]))
    f = germ_at(R,1024)
    println(r,"   |Δg(−i)| = ",Float64(δ),"   state radius at −1024i = ",Float64(f.error))
    @assert δ < 1e-30 && f.error < 1e-30 && f.z == -1024im
end
rotated(PIII(1//10,-1//12,-1//4,1//4),PIII(im*(1//10),-im*(1//12),1//4,-1//4),(1,1//8))
rotated(PV(1//32,-1//32,1//32,-2),PV(1//32,-1//32,im/32,2),(-1,1//8))
