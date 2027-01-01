# scripts/cap julia --project=lib/Painleve examples/connection_pii_elliptic.jl
using PadeTaylor, Painleve
import Nemo
setprecision(BigFloat,256)

function marking(f,v,α=0)
    K = Nemo.AcbField(256)
    e = PII(α)
    s = stokes(e,0,v)
    L = pii_boutroux(e,s,Painleve._pi(K(0))*f)
    q = pii_boutroux_stokes(L)
    @assert all(Nemo.contains_zero,q.-s)
    println("α = ",α," origin ",v,"  φ/π = ",f,"   shears round trip ",Float64(maximum(abs,q.-s),RoundUp))
    g = Germ(Complex{BigFloat}(0),Complex{BigFloat}.(v))
    F = Atlas(ODE(e),g;kernel=PadeKernel(26,26),tol=big"1e-22",germ_tol=big"1e-34")
    @assert iscovered(cover!(F,Segment(g.z,43Painleve._ordinary(L.λ));tasks=1,maxcharts=2000))
    println(length(F)," charts")
    for j in (30,60,120,165)
        t = K(j)
        X = exp(2log(3t/2)/3)
        x = L.λ*X
        y,d = K.(Tuple(germ_at(F,Painleve._ordinary(x)).state))
        Y = L.λ*t*((d^2-y^4-x*y^2)/X^2-L.A)-4α*L.λ*y/(3sqrt(X))
        a,n,m = Painleve._boutroux_cell(L,t)
        p,w = Painleve._jacobi_point(L,a,n)
        β = Painleve._jacobi_beta(L,a,n,m)
        dv,db = abs(y/sqrt(X)-p),abs(Y-β)
        println("t = ",j,"   |v−p| ",Float64(dv),"   |Y−β| ",Float64(db))
        @assert j*dv<6 && j*db<4
    end
    flush(stdout)
end

function far(f)
    s = (-1//2,1//2,0)
    L,M = (pii_boutroux(s,f*Painleve._pi(Nemo.AcbField(bits)(0));bits) for bits in (256,384))
    println("φ/π = ",f)
    t = big(10)^39
    a,b = pii_boutroux_state(t,L),pii_boutroux_state(t,M)
    for k in (:scaled,:slope,:correction)
        y,w = getproperty(a,k),getproperty(b,k)
        println(k," = ",y)
        @assert Nemo.overlaps(parent(w)(y),w)
        @assert Nemo.radius(real(y))+Nemo.radius(imag(y))<1//big(10)^30
    end
    g = pii_boutroux_germ(Painleve._ordinary(a.z),L)
    println("Germ error in physical coordinates ",Float64(g.error,RoundUp))
    p = pii_boutroux_pole(L,big(10)^37)
    q = pii_boutroux_pole(M,p.n,p.m)
    println("Pole of residue ",p.residue," at ",p.position)
    @assert Nemo.overlaps(parent(q.position)(p.position),q.position)
    @assert Nemo.radius(real(p.position))+Nemo.radius(imag(p.position))<1//big(10)^40
    flush(stdout)
end
far(5//6)
far(-3//4)
marking(5//6,(0.125,-0.25))
marking(3//4,(0.25im,0.125))
marking(5//6,(0.125,-0.25),1//5)
marking(3//4,(0.25im,0.125),1//5)
