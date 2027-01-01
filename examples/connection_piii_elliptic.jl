# scripts/cap julia --project=lib/Painleve examples/connection_piii_elliptic.jl
using PadeTaylor, Painleve
import Nemo
setprecision(BigFloat,256)
function check(φ,e,z,v)
    K = Nemo.AcbField(256)
    data = monodromy_data(e,z,v)
    L = piii_boutroux(e,data,φ)
    o(x)=ComplexF64(Painleve._ordinary(x))

    flush(stdout)
    Δ = legendre_coordinates(L).-L.coordinates
    @assert all(Nemo.contains_zero,Δ)
    println(e,"   φ = ",φ,"   round trip ",Float64(maximum(abs,Δ),RoundUp))
    g = Germ(Complex{BigFloat}(z),Complex{BigFloat}.(v))
    A = Atlas(ODE(e),g;kernel=PadeKernel(26,26),tol=big"1e-22",germ_tol=big"1e-34")
    @assert iscovered(cover!(A,Segment(g.z,805Painleve._ordinary(L.λ/L.k));tasks=1,maxcharts=2000))
    println(length(A)," charts")
    for j in (120,180,360,800)
        x = L.λ*j
        y,d = K.(Tuple(germ_at(A,Painleve._ordinary(x/L.k)).state))
        q,w = y/L.factor,d/(L.k*y)
        u = (q+1/q)/2
        D = x*(u^2-L.A-4w^2)+L.α*q-L.β/q
        s,n,m = Painleve._boutroux_cell(L,K(j))
        p,r,χ = Painleve._third_point(L,s,n,m)
        B = Painleve._pv_beta(L,s,n,m)
        println("t = ",j,"   Δq = ",o(q-p-χ),"   Δp = ",o(u-p),"  ΔD = ",o(D-B))
        @assert j*abs(q-p-χ)<6 && j*abs(D-B)<25
        flush(stdout)
    end
    for j in 0:4
        try
            a = piii_boutroux_state(big(10)^41+j,L)
            println("t = 10^41 + ",j,"   y = ",a.value,"   y′ = ",a.derivative)
            @assert Nemo.radius(real(a.value))+Nemo.radius(imag(a.value))<1//big(10)^30
            return
        catch err
            err isa DomainError && j<4 || rethrow()
        end
    end
end
check(1//2,PIII(1//2,-1//3,4,-4),.125,(1.25,0.5im))
check(-1//2,PIII(1//2,-1//3,4,-4),.125,(1.25,0.5im))
