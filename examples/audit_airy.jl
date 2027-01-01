# scripts/cap julia --project=lib/Painleve examples/audit_airy.jl
# Endpoint resolvent of the *square* of the Hankel operator on the horizontal
# ray. Clenshaw–Curtis includes zero, so the endpoint is an unknown in the
# solve. No divided differences, derivatives or Painlevé continuation.
# https://arxiv.org/abs/hep-th/9211141 (Tracy and Widom)
using PadeTaylor, Painleve, LinearAlgebra, Printf
import Nemo

function endpoint(z, k, n, L)
    @assert iseven(n)
    t = [cospi(big(1.)*i/n) for i in 0:2n-1]
    x = [L*(1-t[j+1])/2 for j in 0:n]
    w = [L*(1-sum(r -> (r==n÷2 ? 1 : 2)*t[mod(2r*j,2n)+1]/(4r^2-1),1:n÷2))/n for j in 0:n]
    w[1]/=2
    w[end]/=2
    K=Nemo.AcbField(192)
    B=zeros(Complex{BigFloat},n+1,n+1)
    for i in axes(B,1), j in 1:i
        a = k*Painleve._ordinary(Nemo.airy_ai(K(big(z)+x[i]+x[j])))
        B[i,j],B[j,i] = a*w[j],a*w[i]
    end
    return ((I-B*B) \ (B[:,1]/w[1]))[1]
end

function check_air()
    worst=0.
    for (k,u,zs) in ((1,hastings_mcleod(),(-3.2+1.4im,0.3-2.1im,2+1.5im,12.25+3im)),
                      (-0.625,ablowitz_segur(-0.625),(-3.2+1.4im,0.3-2.1im,2+1.5im,12.25+3im)),
                      (1e12,pii_airy(1e12),(13.,complex(13.),13+0.2im)))
        for z in zs
            y,e=value_and_error(u,z)
            a=endpoint(z,k,64,16)
            b=endpoint(z,k,88,20)
            d,r=Float64(abs(a-b)/e),Float64(abs(y-b)/e)
            println("k = ",k,", z = ",z,", quadrature change and defect / estimate ", (d,r))
            flush(stdout)
            worst=max(worst,r,10d)
        end
    end
    @assert worst<=1
end
abspath(PROGRAM_FILE) == @__FILE__() && check_air()
