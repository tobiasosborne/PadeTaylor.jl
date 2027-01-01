# Matching at zero. See matching.md for the two gauges and limits.
export monodromy_chart

_turn(h) = (w=exp(2parent(h)(im)*_pi(h)*h); (w,zero(w),zero(w),inv(w)))
function _turn_from_shears(m,(a,b))
    return _mul(_turn(m),(1+a*b,-b,-a,one(a)))
end

function _half_exponent(M)
    x = (M[1]+M[4])/2
    i = parent(x)(im)
    return -i*log(x+i*sqrt(1-x^2))/(2*_pi(x))
end

function _kummer(m,h,U)
    i = parent(m)(im)
    f(r) = exp(i*_pi(m)*(r-m))*Nemo.gamma(-2r)*Nemo.rgamma(-m-r)
    g(r) = -U*Nemo.gamma(-2r)*Nemo.rgamma(1+m-r)
    return (f(h),g(h),f(-h),g(-h))
end

function _basis_scale(M,C,h)
    N = _conjugate(C,_turn(h))
    r = M[2]/N[2]
    isfinite(r) && !Nemo.contains_zero(r) || throw(DomainError(r,"Singular Kummer comparison"))
    return (one(r),zero(r),zero(r),r)
end

function _gauss(A,B,h)
    i = parent(h)(im)
    function f(u,r,s)
        return exp(i*_pi(h)*(r-u))*Nemo.gamma(1+s-r)*Nemo.gamma(-2u)*
            Nemo.rgamma(B-r-u)*Nemo.rgamma(1+s-B-u)
    end
    return (f(A,h-1,-h)/(1-2h),f(A,-h,h-1),f(-A,h-1,-h)/(1-2h),f(-A,-h,h-1))
end

"""
    monodromy_chart(e, data; bits=256)

From the direct monodromy data of a solution in the nonresonant
two-power family, recover its `CriticalChart` at zero. See matching.md.
PIII requires γ>0, δ<0 and PV requires δ<0, with positive real time
marking. PVI uses `jimbo_chart`. Assumes a regular point of the
connection formulas. Logarithmic limits are excluded.
"""
function monodromy_chart(e::Equation{5},data;bits=256)
    K = Nemo.AcbField(bits)
    k = sqrt(-2K(parameters(e)[4]))
    iszero(imag(k)) && real(k)>0 || throw(DomainError(k,"Need real δ<0"))
    A,B,m = data.exponents
    M0,M1 = data.loops
    M = _mul(M1,M0)
    h = _half_exponent(M)
    C = _kummer(m,h,-m-h)
    D = _gauss(A,B,h)
    scale = _basis_scale(M,C,h)
    N = _conjugate(_inv2(_mul(C,scale)),M0)
    c = N[3]/_conjugate(D,_turn(A))[3]
    L = 2h*(A+B-h)*exp(2h*log(k))/((m+h)*c)
    isfinite(L) || throw(DomainError(L,"Singular PV amplitude"))
    return CriticalChart(e,2h,L;bits)
end

function monodromy_chart(e::Equation{3},data;bits=256)
    K = Nemo.AcbField(bits)
    _,_,γ,δ = K.(parameters(e))
    p,c = sqrt(γ)/4,sqrt(-δ)/4
    iszero(imag(p)) && iszero(imag(c)) && real(p)>0 && real(c)>0 ||
        throw(DomainError((γ,δ),"Need γ>0 and δ<0"))
    m,n = data.exponents[1],-data.exponents[2]
    J = (zero(m),one(m),one(m),data.zero[1])
    M = _turn_from_shears(m,data.infinity)
    N = _conjugate(J,_turn_from_shears(-n,data.zero))
    h = _half_exponent(M)
    C,D = _kummer(m,h,one(m)),_kummer(n,h,one(n))
    F,G = _mul(C,_basis_scale(M,C,h)),_mul(D,_basis_scale(N,D,h))
    W = _mul(_mul(F,data.connection),_mul(J,_inv2(G)))
    L = -c*(h+n)*W[3]/(2h^2*W[2]*exp(2h*log(4p*c)))
    isfinite(L) || throw(DomainError(L,"Singular PIII amplitude"))
    return CriticalChart(e,1-4h,L;bits)
end

monodromy_chart(::Equation{6},data;kwargs...) = jimbo_chart(data;kwargs...)
