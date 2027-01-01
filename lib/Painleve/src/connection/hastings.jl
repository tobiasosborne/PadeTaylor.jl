export hastings_mcleod_left

"""
    hastings_mcleod_left(z; order=22, bits=256)

Enclose the positive Hastings–McLeod solution of PII(0) and its
derivative on the distant negative ray. For the triple (−1,1,0) the
two-wave logarithm hits the cut here. This algebraic chart uses
positivity to control the exponentially small ambiguity. See hastings.md.
"""
function hastings_mcleod_left(z;order=22,bits=256)
    R = Nemo.ArbField(bits)
    x = -R(z)
    x>0 && order>=1 || throw(DomainError((z,order)))
    t = 2x*sqrt(2x)/3
    p = 2order+2
    T = R(max(40,6p//5))
    t>T || throw(DomainError(z,"Use a more distant point or lower order"))
    ring,Z = Nemo.polynomial_ring(R,"Z";cached=false)
    H = zero(ring)
    h = R(1)
    for n in 1:order
        h = (4(n-1)^2-R(1//9))*h/T^2-Nemo.coeff((3+H)*H^2,n)/2
        Nemo.setcoeff!(H,n,h)
    end
    sum(abs(Nemo.coeff(H,n)) for n in 1:order)<R(1//100) ||
        throw(DomainError(z,"Large Hastings–McLeod polynomial"))
    F = (3+H)*H^2
    B = abs((4order^2-R(1//9))*h/T^2)+sum(abs(Nemo.coeff(F,n)) for n in order+1:3order)/2
    C = B/(R(3//4)-(p/T)^2)
    β = R(6//7)
    a = exp(-β*(t-T))/4
    b = (T/t)^p
    ew = a+C*b
    ev = 2a*(1/β+1/(t*β^2))+(2C+B)*b*t/(p-2)
    r = (T/t)^2
    W = Nemo.ball(1+Nemo.evaluate(H,r),ew)
    V = Nemo.ball(-2r*Nemo.evaluate(Nemo.derivative(H),r)/t,ev)
    return (;value=sqrt(x/2)*W,derivative=-W/(2sqrt(2x))-x*V)
end
