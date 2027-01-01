# scripts/cap julia --project=lib/Painleve examples/connection_elliptic.jl
using PadeTaylor, Painleve
import Nemo
setprecision(BigFloat,256)

# Check the markings of the two cycles independently, by continuation
# through the first three dozen poles from ordinary data at the origin.
function marking(v)
    e,K = PI(),Nemo.AcbField(256)
    s = stokes(e,0,v)
    L = pi_elliptic_parameters(s)
    g = Germ(Complex{BigFloat}(0),Complex{BigFloat}.(v))
    A = Atlas(ODE(e),g;kernel=PadeKernel(26,26),tol=big"1e-22",germ_tol=big"1e-34")
    @assert iscovered(cover!(A,Segment(g.z,Complex{BigFloat}(78));tasks=1,maxcharts=2000))
    println("Origin ",v,"  ",length(A)," charts")
    for n in (10,20,36)
        t = n*L.Ω+real(L.shift)+L.Ω/5
        x = BigFloat(exp(4log(5t/4)/5))
        y,d = K.(Tuple(germ_at(A,x).state))
        b = t*((d^2-4y^3-2x*y)/(K(x)*sqrt(K(x)))-L.A)
        a = K(t)-L.shift
        p,w = Painleve._elliptic_point(L,a)
        β = Painleve._elliptic_beta(L,a)
        dy,db = abs(y/sqrt(K(x))-p),abs(b-β)
        println(n," periods   |v−℘| ",Float64(dy),"   |B−β| ",Float64(db))
        @assert n*dy<1//4 && n*db<1//4
    end
    flush(stdout)
end

function far_end()
    s = (im,im,0,0,im)
    L,M = (pi_elliptic_parameters(s;bits) for bits in (256,384))
    println("A = ",L.A,"   Ω = ",L.Ω)
    read(L) = pi_elliptic_state(parent(L.τ)(big(10)^37)+parent(L.τ)(im)*L.H/8,L)
    u,v = read(L),read(M)
    for k in (:scaled,:slope)
        y,w = getproperty(u,k),getproperty(v,k)
        println(k," = ",y)
        @assert Nemo.overlaps(parent(w)(y),w) && Nemo.radius(real(y))+Nemo.radius(imag(y))<1//big(10)^30
    end
    a = pi_elliptic_read(big(10)^38*L.Ω,L)
    println("Turning point row   v = ",a.scaled,"   w = ",a.slope)
    @assert Nemo.contains_zero(a.slope) && abs(a.slope)<1//big(10)^30
    p,q = (pi_elliptic_pole(Z,big(10)^36;row=1) for Z in (L,M))
    println("Double pole in cell 10^36 on the real row at ",p.position)
    @assert Nemo.overlaps(parent(q.position)(p.position),q.position)
    @assert Nemo.radius(real(p.position))+Nemo.radius(imag(p.position))<1//big(10)^38
end
far_end()
marking((0,0))
marking((0.125,-0.25))
