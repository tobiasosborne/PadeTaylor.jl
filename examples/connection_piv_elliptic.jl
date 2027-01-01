# scripts/cap julia --project=lib/Painleve examples/connection_piv_elliptic.jl
using PadeTaylor, Painleve
import Nemo
setprecision(BigFloat,256)

function check(φ,e,z,v)
    K = Nemo.AcbField(256)
    S = stokes(e,z,v)
    L = piv_boutroux(e,S,φ)
    p = piv_boutroux_products(L)
    Δ = p .- S.products[2:3]
    println(e,"   φ = ",φ,"   products round trip ",Float64(maximum(abs,Δ),RoundUp))
    @assert all(Nemo.contains_zero,Δ)
    g = Germ(Complex{BigFloat}(z),Complex{BigFloat}.(v))
    G = Atlas(ODE(e),g;kernel=PadeKernel(26,26),tol=big"1e-22",germ_tol=big"1e-34")
    @assert iscovered(cover!(G,Segment(g.z,21Painleve._ordinary(L.λ));tasks=1,maxcharts=2000))
    println(length(G)," charts")
    for n in (30,60,120,200)
        r = piv_boutroux_leading(n,L)
        x = r.z
        y,d = K.(Tuple(germ_at(G,Painleve._ordinary(x)).state))
        q,w,T = y/x,d/x^2,x^2/2
        D = T*(w^2/q-(q+2)^2*q-4L.A)+2L.α*q+L.β/(2T*q)
        dq,dd = abs(q-r.scaled),abs(D-r.correction)
        println("t = ",n,"   |Q−p| ",Float64(dq),"   |D−β₀| ",Float64(dd))
        @assert n*dq<4 && n*dd<8
    end
    M = piv_boutroux(e,stokes(e,z,v;bits=384),φ;bits=384)
    t = big(10)^40
    a,b = piv_boutroux_state(t,L),piv_boutroux_state(t,M)
    for k in (:scaled,:slope,:correction)
        y,w = getproperty(a,k),getproperty(b,k)
        println(k," = ",y)
        @assert Nemo.overlaps(parent(w)(y),w)
        @assert Nemo.radius(real(y))+Nemo.radius(imag(y))<1//big(10)^30
    end
    flush(stdout)
end
check(1//4,PIV(1//4,-2//9),1,(.75,-.25))
check(-1//8,PIV(1//3,1//5),1,(1.25,0.125im))

function rotations()
    e = PIV(1//5,-2//9)
    s = stokes(e,1,(0.75,-0.25))
    for ray in 0:3
        r = stokes(PIV((-1)^ray//5,-2//9),(-im)^ray,(0.75*(-im)^ray,-0.25))
        for φ in (1//4,-1//4)
            L = piv_boutroux(e,s,φ;ray)
            p = piv_boutroux_products(L)
            a = p.*L.twist .- r.products[2:3]
            @assert all(Nemo.contains_zero,a)
            println("Quarter turns ",ray,",  φ = ",φ,", product discrepancy ",
                Float64(maximum(abs,a),RoundUp))
            for residue in (-1,1)
                P = piv_boutroux_pole(L,big(10)^40;residue)
                radius = Nemo.radius(real(P.position))+Nemo.radius(imag(P.position))
                println("  residue ",residue,"   pole radius ",Float64(radius,RoundUp))
                @assert radius<1//big(10)^50
            end
        end
    end
end
rotations()
