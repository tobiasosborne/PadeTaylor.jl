# scripts/cap julia --project=lib/Painleve examples/connection_pole_discs.jl
using Painleve, PadeTaylor
import Nemo

# The initial state and both invariants are ball data from a
# higher precision modular computation. Compare all the way to ∞.
function elliptic()
    K = Nemo.AcbField(384)
    box(z) = Ball{BigFloat}(BigFloat(z,RoundDown),BigFloat(z,RoundUp))
    rect(z) = complex(box(real(z)),box(imag(z)))
    for τ in (K(im),K(1//4+im))
        c = elliptic_disc(0,rect(60Nemo.eisenstein_g(4,τ)),rect(140Nemo.eisenstein_g(6,τ)))
        @assert only(singularities(c)).multiplicity==2
        @assert iszero(reciprocal_enclosure(c,0))
        err = zero(BigFloat)
        for k in 0:23, j in 1:8
            z = (j/9*c.domain.radius)*cispi(BigFloat(k)/12)
            y = inv(Nemo.weierstrass_p(K(z),τ))
            Q = reciprocal_enclosure(c,z)
            @assert complex(BigFloat(real(y)),BigFloat(imag(y))) in Q
            err = max(err,chordal_error_at(c,z))
        end
        println("℘  τ=",τ,"   disc ",Float64(c.domain.radius),"   max spherical error ",Float64(err))
        @assert err<1e-30
    end
end

function check_disc(e,branch)
    c = pole_disc(e,2,1//5;branch)
    z = 2+c.domain.radius/8
    # Forget the pole. Recover and count it by lifting an ordinary germ.
    g = germ_at(ODE(e),c,z)
    A = Atlas(ODE(e),g;maker=PoleDisc())
    p = only(poles(A))
    @assert abs(p.location-2)<=p.error && p.error<1e-30
    x = 2-c.domain.radius/8
    @assert x in first(A)
    B = enclose_state(first(A),x)
    y = enclose_state(c,x)
    @assert all(PadeTaylor.overlaps.(y,B))
    # Independent continuation of the scalar equation past the pole.
    C = Atlas(ODE(e),g;scale=one(BigFloat),kernel=PadeKernel(30,30),tol=big"1e-26",germ_tol=big"1e-36")
    @assert iscovered(cover!(C,Segment(z,x);tasks=1))
    d = chordal(homogeneous(first(A),x),homogeneous(C,x))
    println(e,"   branch ",branch,"   pole radius ",Float64(p.error),
            "   beyond pole |Δ| spherical ",Float64(d))
    @assert d<big"1e-25"
end
elliptic()
for e in (PI(),PII(1//3),PIII(1,2,-3,4),PIV(1//2,-2),PV(1,2,3,4),PVI(1,2,3,4))
    for branch in (e isa Equation{1} ? (1,) : (-1,1))
        check_disc(e,branch)
    end
end

for e in (PIII(1,2,0,4),PV(0,2,3,4),PVI(0,2,3,4))
    check_disc(e,1)
end
