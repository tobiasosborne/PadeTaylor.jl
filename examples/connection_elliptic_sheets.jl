# scripts/cap julia --project=lib/Painleve examples/connection_elliptic_sheets.jl
using PadeTaylor, Painleve
import Nemo
setprecision(BigFloat,256)
function compare(third)
    e = third ? PIII(1//2,-1//3,4,-4) : PV(1//8,-1//18,1//3,-1//2)
    f = third ? e : PV(1//18,-1//8,1//3,-1//2)
    x = big"0.125"
    state = big.((0.875+0.125im,0.25-0.375im))
    eq = ODE(incoordinate(e,Exponential()))
    data = monodromy_data(e,x,(state[1],state[2]/x))
    chart = third ? piii_boutroux : pv_boutroux
    read = third ? piii_boutroux_state : pv_boutroux_state
    for j in (1,-1,2,-2,3,-3)
        w = liftpath(eq,Complex{BigFloat}[log(x),log(x)+j*big(π)*im],state;punctures=(),order=112,tol=big"1e-68")
        u,v=w.state
        s = iseven(j) ? (u,v/x) : third ? (-u,-v/x) : (1/u,-v/(x*u^2))
        e2 = iseven(j) ? e : f
        d = monodromy_data(e2,x,s)
        for φ in (1//2,-1//2)
            L=chart(e,data,φ;ray=j)
            M=chart(e2,d,φ)
            D=L.coordinates./M.coordinates .- 1
            δ = maximum(y->Float64(abs(y),RoundUp),D)
            println(third ? "PIII" : "PV"," j = ",j," φ = ",φ,"  relative spectral discrepancy ≤ ",δ)
            @assert δ<1e-30
            for k in 0:12
                try
                    t = big(10)^41+k
                    a,b=read(t,L),read(t,M)
                    value,slope = iseven(j) ? (b.value,b.derivative) :
                        third ? (-b.value,b.derivative) : (1/b.value,b.derivative/b.value^2)
                    @assert Nemo.contains_zero(a.z-(-1)^j*b.z)
                    @assert Nemo.contains_zero(a.value-value)
                    @assert Nemo.contains_zero(a.derivative-slope)
                    @assert Nemo.radius(real(a.value))+Nemo.radius(imag(a.value))<1//big(10)^30
                    break
                catch err
                    err isa DomainError && k<12 || rethrow()
                end
            end
            flush(stdout)
        end
    end
end
compare(true)
compare(false)
