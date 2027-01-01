# scripts/cap julia --project=lib/Painleve examples/connection_pv_elliptic.jl
using PadeTaylor, Painleve
import Nemo
setprecision(BigFloat,256)
function check(φ,e,z,v)
    K = Nemo.AcbField(256)
    data = monodromy_data(e,z,v)
    L = pv_boutroux(e,data,φ)

    Δ = legendre_coordinates(L).-L.coordinates
    @assert all(Nemo.contains_zero,Δ)
    println(e,"   φ = ",φ,"   round trip ",Float64(maximum(abs,Δ),RoundUp))
    g = Germ(Complex{BigFloat}(z),Complex{BigFloat}.(v))
    A = Atlas(ODE(e),g;kernel=PadeKernel(26,26),tol=big"1e-22",germ_tol=big"1e-34")
    @assert iscovered(cover!(A,Segment(g.z,205Painleve._ordinary(L.λ/L.k));tasks=1,maxcharts=2000))
    println(length(A)," charts")
    for j in (30,60,120,200)
        x = L.λ*j
        y,d = K.(Tuple(germ_at(A,Painleve._ordinary(x/L.k)).state))
        q,w = (y+1)/(y-1),-2d/(L.k*(y-1)^2)
        G = 2L.d*L.θ*q+L.d^2+L.θ^2
        D = x*(4(w^2-G/x^2)/(1-q^2)-(L.A-q^2))-4L.γ*q
        s,n,m = Painleve._boutroux_cell(L,K(j))
        p,r = Painleve._legendre_point(L,s,n)
        B = Painleve._pv_beta(L,s,n,m)
        println("t = ",j,"   Δp = ",ComplexF64(Painleve._ordinary(q-p)),
            "  ΔD = ",ComplexF64(Painleve._ordinary(D-B)))
        if j == 200
            literal = Painleve._legendre_point(L,s-L.a-L.b,n)[1]
            println("Theorem 2.1 with the two extra πi terms, |Δp| = ",
                    Float64(abs(q-literal),RoundUp))
            @assert abs(q-literal)>1 && abs(q-p)<1//100
        end
        @assert j*abs(q-p)<4 && j*abs(D-B)<6
        flush(stdout)
    end
    for j in 0:4
        try
            a = pv_boutroux_state(big(10)^41+j,L)
            println("t = 10^41 + ",j,"   y = ",a.value,"   y′ = ",a.derivative)
            @assert Nemo.radius(real(a.value))+Nemo.radius(imag(a.value))<1//big(10)^30
            return
        catch err
            err isa DomainError && j<4 || rethrow()
        end
    end
end
check(1//2,PV(1//8,-1//8,1//3,-1//2),1,(-1.,.125))
check(-1//2,PV(1//8,-1//8,1//3,-1//2),1,(-1.,.125))
