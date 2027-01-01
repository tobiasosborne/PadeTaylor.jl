# scripts/cap julia --project=lib/Painleve examples/audit_word.jl
# Long words into PII(4). The monic staircase Schur polynomials for
# exp(z t − 4t³/3) give a check on all features and three different reads.
using PadeTaylor, Painleve, Printf
import Nemo

function staircase(z)
    p = z^6+20z^3-80
    q = z^10+60z^7+11200z
    dp = 6z^5+60z^2
    dq = 10z^9+420z^6+11200
    return p, q, dp, dq
end
function schur(z)
    p,q,dp,dq = staircase(z)
    return dp/p-dq/q, q/11261*exp((1-z^3)/24), dq/q-z^2/8
end
function feature_ratio(fs,poly)
    inside=filter(f->abs(f.location)<4.,fs)
    roots=Painleve._ordinary.(Nemo.roots(poly; target=180))
    @assert length(inside)==length(roots) && all(f->f.multiplicity==1,inside)
    worst=0.
    for f in inside
        d,i = findmin(x->abs(x-f.location),roots)
        worst=max(worst,Float64(d/f.error))
        deleteat!(roots,i)
    end
    return worst
end
function check_word(n)
    u=pii_rational(n)
    cover!(u, Box(-4.2,4.2,-4.2,4.2))
    if n==3
        z=only(filter(f->abs(f.location)<1e-3,zeros(atlas(u))))
        @assert z.multiplicity==2 && abs(z.location)<=z.error
    end
    Φ=translation(Roots(PII(n)), (n-4,4-n))
    v=map(Φ,u)
    B=atlas(v)
    T=tau(B;at=complex(1.0))
    H=hamiltonian(T)
    _,x=Nemo.polynomial_ring(Nemo.AcbField(256),"x")
    p,q,dp,dq=staircase(x)
    locations=(feature_ratio(poles(B),p*q),feature_ratio(zeros(B),dp*q-dq*p),
               feature_ratio(zeros(T),q),feature_ratio(poles(H),q))
    println("From P II(",n,")   ",Φ.word,"   poles, zeros, τ zeros and H poles / estimate ",locations)
    flush(stdout)
    worst=zeros(4)
    for i in 1:39,j in 1:39
        z=complex((i-20.1)/5,(j-20.2)/5)
        y,t,h=schur(big(z))
        for (k,(read,ref,e)) in enumerate(((B(z),y,error_at(B,z)),(T(z),t,error_at(T,z)),
                                        (H(z),h,error_at(H,z)),(exp(logtau(T,z)),t,error_at(T,z))))
            worst[k]=max(worst[k],Float64(abs(read-ref)/e))
        end
    end
    println("1,521 points   q, τ, H, exp(log τ) defects / estimate ",worst)
    flush(stdout)
    return max(maximum(worst),maximum(locations))
end
abspath(PROGRAM_FILE) == @__FILE__() && @assert maximum(check_word,1:3)<=1
