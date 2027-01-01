# scripts/cap julia --project=lib/Painleve examples/certified_sheet.jl
# The Riccati solution q=z(1−b)/(z−b) obeys z(z−1)q′=q(q−1).
# Differentiating gives q″=2(q−z)q′/(z(z−1)), also the PVI
# force after the first derivative is eliminated with this identity.
using PadeTaylor, Painleve
import Nemo

function check_sheet()
    b = 5//8+im//8
    e = PVI(1//2,0,0,1//2)
    t = 1//2
    state = ((1-b)*t/(t-b),-b*(1-b)/(t-b)^2)
    S = pvi_surface(e,t,state;turns=0,height=1.5)
    A = S.sheets[SheetWord()]
    K = Nemo.AcbField(256)
    function discrepancy(z,x,stated)
        u,v = K(1-b)*z,z-K(b)
        s = K(x)
        err = abs(s*v-u)/(sqrt(1+abs2(s))*sqrt(abs2(u)+abs2(v)))
        return BigFloat(err/stated,RoundUp)
    end
    # Compare physical reads (including the inverse λ map) and every
    # interior chart from computations of λ at exact dyadic arguments.
    physical = maximum(1:400) do k
        z = 0.5+0.38sqrt(k/400)*cispi(k*0.7639320225002103)
        discrepancy(K(z),S(z),chordal_error_at(S,z))
    end
    modular = maximum(A) do c
        τ = center(c)
        discrepancy(Nemo.modular_lambda(K(τ)),A(τ),chordal_error_at(A,τ))
    end
    ref = K(im)*Nemo.elliptic_k(1-K(b))/Nemo.elliptic_k(K(b))
    p = only(poles(A))
    ratio = abs(K(p.location)-ref)/p.error
    println("VI   ",length(A)," charts   max proved/stated   physical ",Float64(physical,RoundUp),
        "   modular ",Float64(modular,RoundUp),"   pole ",Float64(ratio,RoundUp))
    flush(stdout)
    @assert max(physical,modular)<=1 && ratio<1

    # A second proof through the pole, using only the differential
    # equation and the same exact initial state. No modular map.
    g = Germ(Complex{BigFloat}(t),Complex{BigFloat}.(state))
    B = Atlas(ODE(e),g;maker=CertifiedContinuation(;order=72,digits=42),tol=big"1e-14")
    r = cover!(B,Segment(g.z,Complex{BigFloat}(2b-t));maxcharts=400)
    println("VI   ",length(B)," physical discs   ",r.reason)
    @assert iscovered(r)
    q = only(poles(B))
    println("VI   error radius about ",ComplexF64(q.location),"   ",Float64(q.error,RoundUp))
    @assert abs(Painleve._CB(q.location)-Painleve._CB(b)).hi<=q.error<1e-20
end
check_sheet()
