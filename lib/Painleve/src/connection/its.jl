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
