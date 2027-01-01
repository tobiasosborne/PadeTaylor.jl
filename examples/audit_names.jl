# scripts/cap julia --project=lib/Painleve examples/audit_names.jl
# Exact degenerations across the named families. A nonzero free parameter
# in the left tronquée selects an Airy ratio, including its nonreal poles.
using PadeTaylor, Painleve, Printf
import Nemo

function ratio(u, z, want)
    y,e=value_and_error(u,z)
    return Float64(abs(y-want)/e)
end
function left(z, h)
    # q′=q²+z/2, q=−f′/f. The Wronskian gives h=−λ/√2
    # when f(z)=Bi(−c z)+λ Ai(−c z) and c=2^(-1/3).
    c=inv(cbrt(big(2.0)))
    λ=-sqrt(big(2.0))*h
    w=Nemo.AcbField(256)(-c*z)
    Painleve._ordinary(c*(Nemo.airy_bi_prime(w)+λ*Nemo.airy_ai_prime(w))/(Nemo.airy_bi(w)+λ*Nemo.airy_ai(w)))
end
function audit_names()
    worst=0.
    function record(name,f)
        r=try f() catch e
            println(name," failed ",sprint(showerror,e)[1:min(end,260)])
            Inf
        end
        println(name," worst ratio ",r)
        flush(stdout)
        worst=max(worst,r)
    end
    for (name,make,exact) in (
        ("P II, α=1",()->pii_tronquee(1,0),z->-inv(z)),
        ("P II left, α=1/2",()->pii_tronquee_left(1//2,1//5),z->left(z,1//5)),
        ("P IV large",()->piv_tronquee(0,-2,0),z->-2z),
        ("P IV diagonal",()->piv_tronquee(0,-2//9,0;c=-2//3),z->-2z/3),
        ("P IV small",()->piv_tronquee(2,-2,0;c=1,power=-1),z->inv(z)))
        record(name,()->begin
            u=make()
            maximum(z->ratio(u,z,exact(big(z))),(-2.2+0.5im,0.2-0.8im,1.5+0.25im,4.0+1.0im))
        end)
    end
    # At zero the two limits are conjugate rotations of the certified germ.
    for (s,m) in ((0,1),(im,-1))
        record("P I, s=$s",()->ratio(pi_tronquee(s),complex(0.),cispi(4big(m)/5)*big"-0.18755430834049489384"))
    end
    # Halving the branch point at u=0 gives u²=z. The zeta duplication
    # formula changes the sign for Hitchin. A turn at zero exchanges roots.
    for (f,sign) in ((pvi_picard,-1),(pvi_hitchin,1))
        record(string(f),()->begin
            S=f(0,1//4)
            @assert length(S)==2 && S.loops==([2,1],[1,2])
            maximum(Iterators.product((0.2+0.1im,0.5+0im,0.9-0.3im),1:2)) do (z,branch)
                w=sign*(-1)^(branch-1)*sqrt(big(z))
                y=S(z;branch)
                Float64(abs(y-w)/sqrt((1+abs2(w))*(1+abs2(y)))/chordal_error_at(S,z;branch))
            end
        end)
    end
    @assert worst<=1
end
abspath(PROGRAM_FILE) == @__FILE__() && audit_names()
