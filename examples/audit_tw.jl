# scripts/cap julia --project=lib/Painleve examples/audit_tw.jl
# Airy endpoint identities independent of quadrature. Put A=Ai(x), B=A′.
# By differentiation ∫ A² = B²−xA² and ∫ (t−x)A(t)² = (2x²A²−AB−2xB²)/3.
# For ∫ A, integrate the entire Taylor series from zero and subtract from 1/3.
# The nonlinear relative correction at x>=18 is <1e-44 before cancellation.
using Painleve, PadeTaylor, Printf
import Nemo

function airy_moments(x)
    setprecision(BigFloat, 1152) do
        R = Nemo.ArbField(precision(BigFloat))
        A,B = BigFloat(Nemo.airy_ai(R(x))), BigFloat(Nemo.airy_ai_prime(R(x)))
        t = big(x)
        terms = [BigFloat(Nemo.airy_ai(R(0))),t*BigFloat(Nemo.airy_ai_prime(R(0))),zero(t)]
        for n in 3:2400
            push!(terms, terms[n-2] * t^3 / (n*(n-1)))
        end
        integral = inv(big(3.0)) - t*sum(i -> terms[i]/i, eachindex(terms))
        return A, B^2-t*A^2, (2t^2*A^2-A*B-2t*B^2)/3, integral
    end
end

function check_tw()
    worst = 0.0
    for x in (18.,18.25,24.,32.,48.,60.)
        a,e,m,i = airy_moments(x)
        for β in (1,2,4)
            F = tracy_widom(β)
            l,d = β == 1 ? (-(m+i)/2,(e+a)/2) : β == 2 ? (-m,e) :
                  (-m/2+log1p(2sinh(i/4)^2),e/2-a*tanh(i/2)/2)
            v = -expm1(l)
            den = d*exp(l)
            err = maximum(Float64(abs(y-w)/max(abs(w),big(floatmin(Float64)))) for (y,w) in
                          ((ccdf(F,x),v),(logcdf(F,x),l),(F'(x),den)))
            @printf("β=%d x=%5.2f  ccdf %.9g  scaled defect %.3g\n",β,x,ccdf(F,x),err)
            worst = max(worst,err)
        end
        flush(stdout)
    end
    for β in (1,2,4), x in (-1e300,-1e103,-64.)
        F=tracy_widom(β)
        @assert F(x)==F'(x)==0 && error_at(F,x)==nextfloat(0.0)
        @assert logcdf(F,x)<0 && (x == -1e300 || isfinite(logcdf(F,x)))
    end
    @assert worst <= 1e-14
end
abspath(PROGRAM_FILE) == @__FILE__() && check_tw()
