export its_kapaev

"""
    its_kapaev(e, data; bits=256)

Read κ at +∞ and the amplitude and phase at −∞ of the noncritical
oscillatory Clarkson–McLeod solution of PIV(2a,0), −1/2<a<1/2.
Requires real data known to be on the Clarkson–McLeod family. The
return value uses q(−x) = 2x/3 + amplitude sin(x²/√3 − frequency
log(2√3 x²) + phase) + O(1/x). Phase is modulo 2π. See its.md.
"""
function its_kapaev(e::Equation{4},data;bits=256)
    R,K = Nemo.ArbField(bits),Nemo.AcbField(bits)
    α,β = parameters(e)
    a = R(α)/2
    iszero(β) && abs(2a)<1 || throw(DomainError(e,"Use PIV(2a,0) with |2a|<1"))
    p = Nemo.const_pi(R)
    w = exp(-K(im)*p*a)
    s = data.multipliers
    z = (1-w^2*s[1]/s[3])/(sqrt(p)*Nemo.gamma(a+R(1)/2))
    Nemo.contains_zero(imag(z)) || throw(DomainError(z,"Expected real κ"))
    κ = real(z)
    ρ = 1-2p*sqrt(p)*κ*w/Nemo.gamma(R(1)/2-a)
    0 < abs(ρ) < 1 || throw(DomainError(ρ,"Need 0<|ρ|<1 for the oscillatory parameters"))
    frequency = -log1p(-abs(ρ)^2)/(2p)
    b = sqrt(sqrt(R(3))*frequency)
    phase = -p/4-2p*a/3-imag(Nemo.lgamma(-K(im)*frequency))-angle(ρ)
    return (;κ,amplitude=2sqrt(R(6))*b/3,frequency,phase)
end

export piv_tronquee_products, piv_tronquee_amplitude

function _piv_linear_products(α,β,bits)
    K = Nemo.AcbField(bits)
    i = K(im)
    m,θ = -(1+K(α))/2,sqrt(-K(β)/8)
    π₁ = _pi(m)
    E = exp(-2i*π₁*m)
    p = E*(cospi(2θ)-cospi(2m))
    d = i*π₁*sqrt(π₁)*exp(-2m*log(K(2)))*E*Nemo.rgamma(-m-θ)*Nemo.rgamma(-m+θ)
    return p,d
end

"""
    piv_tronquee_products(α, β, h; bits=256)

The four invariant Stokes products for the PIV tronquée with
u ∼ −2x on the positive axis. Its amplitude h is measured from the
mean of the two lateral solutions in units of x^(-2α) exp(-x²).
See its.md for the saddle and Kummer normalizations.
"""
function piv_tronquee_products(α,β,h;bits=256)
    p,d = _piv_linear_products(α,β,bits)
    t = d*parent(p)(h)
    return p+t,zero(p),zero(p),p-t
end

"""
    piv_tronquee_amplitude(α, β, products; bits=256)

Recover the −2x amplitude from `stokes(e,g).products`. Requires
nonvanishing slope and products consistent with that component.
"""
function piv_tronquee_amplitude(α,β,products;bits=256)
    p,d = _piv_linear_products(α,β,bits)
    a,b,c,f = parent(p).(products)
    Nemo.contains_zero(d) && throw(DomainError(d,"The products do not resolve this amplitude"))
    all(Nemo.contains_zero,(b,c,a+f-2p)) || throw(DomainError(products,"Inconsistent PIV products"))
    return (a-f)/(2d)
end

export piv_small_products, piv_small_amplitude

function _piv_small_parameters(α,c,bits)
    K = Nemo.AcbField(bits)
    i = K(im)
    m,θ = -(1+K(α))/2,K(c)/2
    Nemo.contains_zero(θ) && throw(DomainError(c,"Require c≠0"))
    π₁,ν = _pi(m),m+θ
    E = exp(-2i*π₁*m)
    a = exp(2i*π₁*ν)
    d = -i*π₁*sqrt(π₁)*E*exp((2+2θ+ν)*log(K(2))+i*π₁*ν)*Nemo.rgamma(1+ν)*Nemo.rgamma(1+2θ)
    return a,-E*(a-1)*cospi(2θ),d
end

"""
    piv_small_products(α, c, h; bits=256)

The four invariant Stokes products for PIV(α,−2c²), q ∼ c/x
at +∞ with c ≠ 0. Use the same signed c and amplitude h as in
`piv_tronquee(α,-2c^2,h;c,power=-1)`. See its.md.
"""
function piv_small_products(α,c,h;bits=256)
    a,p,d = _piv_small_parameters(α,c,bits)
    b = p+d*parent(a)(h)
    return b,a-1,inv(a)-1,-b/a
end

"""Recover the amplitude on the signed c/x branch from invariant products."""
function piv_small_amplitude(α,c,products;bits=256)
    a,p,d = _piv_small_parameters(α,c,bits)
    u,v,w,t = parent(a).(products)
    Nemo.contains_zero(d) && throw(DomainError(d,"The products do not resolve this amplitude"))
    all(Nemo.contains_zero,(v-a+1,w-inv(a)+1,t+u/a)) ||
        throw(DomainError(products,"Inconsistent PIV products"))
    return (u-p)/d
end

export piv_diagonal_products, piv_diagonal_amplitude

function _piv_diagonal_parameters(α,β,bits)
    K = Nemo.AcbField(bits)
    i = K(im)
    m,θ = -(1+K(α))/2,sqrt(-K(β)/8)
    π₁ = _pi(m)
    E = exp(2i*π₁*m)
    p = E*cospi(2θ)-K(1//2)
    d = sqrt(π₁*sqrt(K(3)))*exp(i*π₁*(16m-1)/12)
    return inv(E^2),p,d
end

"""
    piv_diagonal_products(α, β, h; bits=256)

The four invariant Stokes products for PIV with q ∼ −2x/3 along
arg x=π/4. The amplitude h multiplies exp(ix²/√3) relative to the
mean of the two lateral solutions. See its.md.
"""
function piv_diagonal_products(α,β,h;bits=256)
    a,p,d = _piv_diagonal_parameters(α,β,bits)
    t = d*parent(p)(h)
    b,f = p+t,a*(p-t)
    return -b*f,b,-one(p),f
end

"""Recover the amplitude on the −2x/3 diagonal from the four products."""
function piv_diagonal_amplitude(α,β,products;bits=256)
    a,p,d = _piv_diagonal_parameters(α,β,bits)
    u,v,w,t = parent(a).(products)
    all(Nemo.contains_zero,(u+v*t,w+1,t-a*(2p-v))) ||
        throw(DomainError(products,"Inconsistent PIV products"))
    return (v-p)/d
end
