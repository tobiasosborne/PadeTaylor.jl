# scripts/cap julia --project=lib/Painleve examples/connection_boutroux.jl
using PadeTaylor, Painleve
import Nemo
setprecision(BigFloat,256)

# At ordinary distances compare with independent initial-value atlases.
function marking(φ,v)
    e,K = PI(),Nemo.AcbField(256)
    L = pi_boutroux(stokes(e,0,v),φ)
    g = Germ(Complex{BigFloat}(0),Complex{BigFloat}.(v))
    A = Atlas(ODE(e),g;kernel=PadeKernel(26,26),tol=big"1e-22",germ_tol=big"1e-34")
    @assert iscovered(cover!(A,Segment(g.z,78Painleve._ordinary(L.λ));tasks=1,maxcharts=2000))
    println("Origin ",v,"  φ = ",φ,"  ",length(A)," charts")
    for n in (30,60,120,165)
        t = K(n)
        a = exp(4log(5t/4)/5)
        x = L.λ*a
        y,d = K.(Tuple(germ_at(A,Painleve._ordinary(x)).state))
        b = L.λ*t*((d^2-4y^3-2x*y)/(a*sqrt(a))-L.A)
        r,j,k = Painleve._boutroux_cell(L,t)
        p,w = Painleve._elliptic_point(L,r)
        β = Painleve._boutroux_beta(L,r,j,k)
        dy,db = abs(y/sqrt(a)-p),abs(b-β)
        println("t = ",n,"   |v−℘| ",Float64(dy),"   |Y−β| ",Float64(db))
        @assert n*dy<5 && n*db<2
    end
    flush(stdout)
end

# At large distances compare 256-bit and 384-bit certified reads.
function far(φ)
    s = (im,im,0,0,im)
    L,M = (pi_boutroux(s,φ;bits) for bits in (256,384))
    println("φ = ",φ,"   A = ",L.A,"   ",L.steps," steps")
    t = big(10)^37
    a,b = pi_boutroux_state(t,L),pi_boutroux_state(t,M)
    for k in (:scaled,:slope,:correction)
        y,w = getproperty(a,k),getproperty(b,k)
        println(k," = ",y)
        @assert Nemo.overlaps(parent(w)(y),w)
        @assert Nemo.radius(real(y))+Nemo.radius(imag(y))<1//big(10)^30
    end
    p = pi_boutroux_pole(L,t)
    q = pi_boutroux_pole(M,p.n,p.m)
    println("Double pole at ",p.position)
    @assert Nemo.overlaps(parent(q.position)(p.position),q.position)
    @assert Nemo.radius(real(p.position))+Nemo.radius(imag(p.position))<1//big(10)^38
    flush(stdout)
end
far(1//8)
far(-1//3)
marking(1//8,(0,0))
marking(-1//3,(0.125,-0.25))
