# The PV Bose gas family in sigma form. See bose.md.
export mccoy_tang, pv_bose_sigma

"""
    mccoy_tang(ξ; bits=256)

McCoy–Tang parameters of the PV Bose gas σ solution with cubic term
ξ x³/(6π) at zero, on the real branch ξ>1. Returns the slope a and
phase φ₀ in φ=x+a log(x)+φ₀ at infinity. See bose.md for conventions.
"""
function mccoy_tang(ξ;bits=256)
    R,K = Nemo.ArbField(bits),Nemo.AcbField(bits)
    y = R(ξ)
    y > 1 || throw(DomainError(ξ,"Use the real ξ>1 branch"))
    p = Nemo.const_pi(R)
    a = log(y-1)/p
    phase = p/2+a*log(R(2))-2imag(Nemo.lgamma(K(1//2)+K(im)*a/2))
    return (;a,phase)
end

# Row n stores harmonic k at degree n+k. Differentiation adds a
# contribution to the next row. Retain all of these contributions for
# the polynomial residual, even after the last coefficient of W.
function _bose_rows(a,N)
    K = parent(a)
    i = K(im)
    ring,Z = Nemo.polynomial_ring(K,"Z";cached=false)
    W,U,V,Y = ntuple(_ -> [zero(ring) for j in 0:N+3],4)
    c = (a^2-1)/2
    W[2] = ((a+i*c)/4) - (a*(1+a^2)/4)*Z + ((a-i*c)/4)*Z^2
    function step!(n)
        for (f,g) in ((W,U),(U,V),(V,Y))
            p = zero(ring)
            for k in -n:n
                v = 2i*k*Nemo.coeff(f[n+1],n+k)
                if abs(k)<n
                    v += (1-n+2i*k*a)*Nemo.coeff(f[n],n-1+k)
                end
                Nemo.setcoeff!(p,n+k,v)
            end
            g[n+1] = p
        end
    end
    function residual(n)
        l = n <= N+3 ? Y[n+1]+4U[n+1] : zero(ring)
        r = n <= N+4 ? V[n]-4W[n]+8a*U[n] : zero(ring)
        s = n <= N+5 ? (1+c)*U[n-1]+a*W[n-1] : zero(ring)
        for j in max(1,n-2-N):min(n-2,N+1)
            r += 6U[j+1]*U[n-j]
        end
        for j in max(1,n-3-N):min(n-3,N)
            s += W[j+1]*U[n-1-j]
        end
        return l+Z*r-4Z^2*s
    end
    step!(1)
    for n in 2:N
        step!(n)
        e = residual(n)
        for k in -n:n
            abs(k)<=1 && continue
            Nemo.setcoeff!(W[n+1],n+k,Nemo.coeff(e,n+k)/(8i*k*(k^2-1)))
        end
        step!(n)
        step!(n+1)
        e = residual(n+1)
        for k in -1:1
            d = iszero(k) ? -4*(n+1) : 8*(n-1)
            Nemo.setcoeff!(W[n+1],n+k,-Nemo.coeff(e,n+1+k)/d)
        end
        step!(n)
    end
    for n in N+1:N+3
        step!(n)
    end
    return W,U,V,[residual(n) for n in N+1:2N+3]
end

_poly_norm(p) = sum(abs(Nemo.coeff(p,j)) for j in 0:Nemo.degree(p);init=zero(abs(Nemo.coeff(p,0))))

"""
    pv_bose_sigma(x, ξ; bits=256, order=40)

Enclosed σ, σ′, σ″ on the positive ray for the McCoy–Tang parameters
of the real Bose gas branch ξ>1. The error concerns the solution with
the specified oscillatory expansion at infinity.
"""
function pv_bose_sigma(x,ξ;bits=256,order=40)
    R,K = Nemo.ArbField(bits),Nemo.AcbField(bits)
    X = R(x)
    X > 0 && order>=2 || throw(DomainError((x,order)))
    (;a,phase) = mccoy_tang(ξ;bits)
    c = (a^2-1)/2
    W,U,V,E = _bose_rows(K(a),order)
    B = sum(_poly_norm(e)/((j+order-1)*X^(j+order-1)) for (j,e) in enumerate(E))
    bound(f) = sum(_poly_norm(p)/X^(j-1) for (j,p) in enumerate(f))+2B
    P,Q = bound(W),bound(U)
    L = 5+8abs(a)+12Q+4*(abs(a)+Q+abs(1+c)+P)/X
    2L < order || throw(DomainError(X,"Increase x or the oscillatory order"))
    z = exp(2K(im)*(X+a*log(X)+phase))
    read(f) = sum(Nemo.evaluate(p,z)/(z*X)^(j-1) for (j,p) in enumerate(f))
    w,u,v = map(f->Nemo.ball(real(read(f)),2B),(W,U,V))
    return (;value=a*X+c+w,derivative=a+u,second=v)
end
