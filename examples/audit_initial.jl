# scripts/cap julia --project=lib/Painleve examples/audit_initial.jl
# Cross-check the first-use functions in the physical variable, with no
# coordinate changes or Padé steps. Clear the denominators of each ODE
# as D y″ = F, then extract coefficient n to solve for y[n+2].
using Painleve, PadeTaylor, Printf
import Nemo

function cleared(i,p,z,y,v)
    i==1 && return one(y),6y^2+z
    i==2 && return one(y),2y^3+z*y+p[1]
    a,b=p[1:2]
    i==4 && return 2y,v^2+3y^4+8z*y^3+4(z^2-a)*y^2+2b
    c,d=p[3:4]
    i==3 && return z*y,z*v^2-y*v+a*y^3+b*y+c*z*y^4+d*z
    i==5 && return 2y*(y-1)*z^2,(3y-1)*z^2*v^2-2y*(y-1)*z*v+
        2(y-1)^3*(a*y^2+b)+2c*z*y^2*(y-1)+2d*z^2*y^2*(y+1)
    U,T=y*(y-1)*(y-z),z*(z-1)
    A,B,C=(y-1)*(y-z),y*(y-z),y*(y-1)
    return 2U*T^2,(A+B+C)*T^2*v^2-2((2z-1)*U*T+C*T^2)*v+
        2(a*U^2+b*z*A^2+c*(z-1)*B^2+d*T*C^2)
end
function physical(i,e,x,(u,v))
    K=Nemo.AcbField(256)
    _,t=Nemo.polynomial_ring(K,"t")
    p=K.(Painleve.parameters(e))
    z=x+t
    q=K(u)+K(v)*t
    for n in 0:44
        v=Nemo.derivative(q)
        D,F=cleared(i,p,z,q,v)
        next=Nemo.coeff(F-D*Nemo.derivative(v),n)/Nemo.coeff(D,0)/((n+1)*(n+2))
        Nemo.setcoeff!(q,n+2,next)
    end
    return q
end

function check_initial()
    K=Nemo.AcbField(256)
    worst=0.
    for (i,e) in enumerate((PI(),PII(1//7),PIII(1.1,0.2,0.3,-1),PIV(0.3,-0.5),PV(1.1,0.2,0.3,-1),PVI(1.1,0.2,0.3,-1)))
        x=i==6 ? 0.5 : i in (3,5) ? 1. : 0.
        state=i<=2 ? (0.1,0.2) : (0.4,0.2)
        q=physical(i,e,x,state)
        r=0.
        for pass in 1:2
            u=painleve(e,x,state)
            for k in -8:8, t in (0.,0.5)
                z=iszero(t) ? x+k/1024 : x+(k+im*t)/1024
                y,err=value_and_error(u,z)
                ref=Nemo.evaluate(q,K(z)-x)
                v=Float64(abs(K(y)-ref),RoundUp)/err
                r=max(r,v)
            end
        end
        println(e,"   68 reads, fresh and stored   worst defect / estimate ",r)
        flush(stdout)
        worst=max(worst,r)
    end
    @assert worst<=1
end
abspath(PROGRAM_FILE) == @__FILE__() && mktempdir() do directory
    withenv("PAINLEVE_STORE"=>directory) do
        check_initial()
    end
end
