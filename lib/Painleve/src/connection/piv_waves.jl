# The polynomial pair, resonance equations and normal form in piv_waves.md.
export piv_wave_state

function _piv_wave_rows(u,v,c,d,N)
    K = parent(u)
    R,Z = Nemo.polynomial_ring(K,"Z";cached=false)
    i = K(im)
    κ = 2c^2/3
    b = κ*u*v
    P = ([u*Z^2],[R(v)])
    function force(j,n,k,square)
        σ = 3-2j
        z = n<2 || abs(k)>n-1 ? zero(u) : Nemo.coeff(P[j][n-1],k+n-1)
        f = -((n-2)//2+i*k*b)*z+i*σ*c*Nemo.coeff(square,k+n+1)
        return n==1 && k==0 ? f-d[j] : f
    end
    function row(j,n)
        σ = 3-2j
        X = P[3-j]
        square = sum(X[l+1]*X[n-l] for l in 0:n-1)
        p = zero(R)
        for k in -n-1:2:n+1
            k==σ && continue
            Nemo.setcoeff!(p,k+n+1,i*force(j,n,k,square)/(k-σ))
        end
        return p
    end
    for n in 1:N
        p,q = row(1,n),row(2,n)
        push!(P[1],p)
        push!(P[2],q)
        isodd(n) && continue
        f,g = ntuple(2) do j
            X = P[3-j]
            low = 2row(3-j,n+1)*X[1]+sum(X[l+1]*X[n+2-l] for l in 1:n)
            force(j,n+2,3-2j,low)
        end
        m = n÷2
        Nemo.setcoeff!(p,n+2,((m+i*b)*f+i*κ*u^2*g)/m^2)
        Nemo.setcoeff!(q,n,((m-i*b)*g-i*κ*v^2*f)/m^2)
    end
    return P,b
end

function _piv_wave_sum(P,b,c,d,T;centered=false,balance=:auto)
    if ESTIMATED[]
        ((u,_),(v,_)),e = _formal_waves(P,b,6,T,1,centered)
        return _widen(u,e),_widen(v,e)
    end
    return _wave_transfer(T,b,6,centered,balance) do t,u
        _piv_raw(P,b,c,d,t,centered,u)
    end
end
function _piv_raw(P,b,c,d,T,centered,endpoint)
    N = length(P[1])-1
    τ,H,E,F = _wave_factors(T,b,6,N,(N-1)//2,centered,endpoint)
    A = [zero(τ) for n in 0:N]
    W = [zero(b),zero(b)]
    for n in 0:N
        r,rmin = sqrt(T)^n,sqrt(τ)^n
        bounds = ntuple(2) do j
            a = zero(τ)
            for k in -n-1:2:n+1
                f = Nemo.coeff(P[j][n+1],k+n+1)
                a += abs(f)*F[k+N+2]/rmin
                W[j] += f*E[k+N+2]/r
            end
            return a
        end
        A[n+1] = max(bounds...)
    end
    suffix = reverse(cumsum(reverse(A)))
    r = sqrt(τ)
    B = c*r*sum(A[j+1]*suffix[N-j+1] for j in 0:N)
    B += sum((n//2+(n+1)*abs(b))*A[n+1] for n in N-1:N)
    isnothing(endpoint) || return W[1],W[2],B/τ,2c*(sum(A)+1)/r
    C = 2c*sum(A)/3
    C < r || throw(DomainError(T,"Singular PIV normal form"))
    D,Emax = inv(1-C/r),1+C/r
    L = 2c*sum(A)*C+C/(2r)+2c*(c*sum(A)^2+max(abs.(d)...)+B/r)/3
    R = 2H*D*B
    2H*D*(L+2c*r*Emax^2*R) < 1 ||
        throw(DomainError(T,"Increase |z| or change the asymptotic order"))
    return W[1],W[2],Emax*R
end

"""
    piv_wave_state(e, x, plus, minus; ray=0, order=48, bits=256)
    piv_wave_state(e, x, parameters; ...)

Two complex waves near z=−ω x, ω=i^ray, for PIV. Around 2x/3 in q/ω use the coefficients
of exp(±iφ), where t=x²/√3, φ=t−(√3/2) plus minus log(6t).
The second form takes the parameters returned by `its_kapaev`.
"""
function piv_wave_state(e::Equation{4},x,plus,minus;ray::Integer=0,order=48,bits=256,balance=:auto)
    K,R = Nemo.AcbField(bits),Nemo.ArbField(bits)
    X = K(x)
    real(X)>0 && (iszero(plus) || iszero(minus) || real(X^2)>0) && order>=1 || throw(DomainError((x,order)))
    α,β = K.(parameters(e))
    ω = K(im)^mod(ray,4)
    α *= ω^2
    θ = sqrt(-β/8)
    a = sqrt(R(3))
    c = a*sqrt(a)/2
    d = ntuple(j->sqrt(a)*(4θ-K(2//3)+(3-2j)*K(im)*2α/a)/4,2)
    P,b = _piv_wave_rows(K(plus),K(minus),c,d,2order)
    return _piv_read(X,P,b,c,d,a,θ,ω,balance)
end
function _piv_read(X,P,b,c,d,a,θ,ω,balance)
    K = parent(X)
    u,v = _piv_wave_sum(P,b,c,d,X^2/a;balance)
    q = 2X/3+u+v
    h = 2X/3-(u+v+K(im)*a*(u-v))/2
    return (;z=-ω*X,value=ω*q,derivative=q*(q-2X+2h)-4θ)
end

function piv_wave_state(e::Equation{4},x,f;bits=256,kwargs...)
    hasproperty(f,:plus) && return piv_wave_state(e,x,f.plus,f.minus;bits,ray=f.ray,kwargs...)
    K = Nemo.AcbField(bits)
    u = -K(im)*f.amplitude*exp(K(im)*f.phase)/2
    return piv_wave_state(e,x,u,conj(u);bits,kwargs...)
end

export piv_waves

"""
    piv_waves(e, g::Germ; ray=0, order=32, bits=256, tol=1e-30)

Recover the two asymptotic parameters at a germ near the ray −i^ray in
the PIV oscillatory regime. The inclusion check accounts for the
error of the supplied germ. Evaluate with `piv_wave_state(e,x,w)`.
"""
function piv_waves(e::Equation{4},g::Germ;ray::Integer=0,order=32,bits=256,tol=big"1e-30")
    K,R = Nemo.AcbField(bits),Nemo.ArbField(bits)
    α,β = K.(parameters(e))
    ω = K(im)^mod(ray,4)
    α *= ω^2
    θ = sqrt(-β/8)
    a = sqrt(R(3))
    c = a*sqrt(a)/2
    d = ntuple(j->sqrt(a)*(4θ-K(2//3)+(3-2j)*K(im)*2α/a)/4,2)
    X = -K(g.z)/ω
    real(X)>0 && real(X^2)>0 || throw(DomainError(g.z,"Use a germ near the selected ray"))
    T = X^2/a
    q,v = _germ_boxes(K,g)
    q /= ω
    h = (v+4θ)/(2q)-q/2+X
    goal = ntuple(j->(q-2X/3+(3-2j)*K(im)*(q+2h-2X)/a)/2,2)
    all(isfinite,goal) || throw(DomainError(q,"Use a regular germ away from zero"))
    function residual(uv,n)
        P,b = _piv_wave_rows(uv...,c,d,2n)
        return Tuple(_piv_wave_sum(P,b,c,d,T;centered=true)) .- goal
    end
    U,V = _invert_waves(residual,goal,order,bits,tol)
    b = a*U*V/2
    angle = K(im)*(T-b*log(6T))
    return (;plus=U*exp(-angle),minus=V*exp(angle),b,ray=mod(ray,4))
end

"""
    piv_waves(e, data::NamedTuple; anchor=0, x=28, ray=0, order=32, bits=256, ...)

Map full PIV spectral data to the two complex oscillatory parameters.
First certify a bulk germ at anchor, then take a Padé atlas to −i^ray x and
invert the local wave chart. The result is conditional on the atlas
continuation error. Assumes the oscillatory regime around −2z/3.
"""
function piv_waves(e::Equation{4},data::NamedTuple;anchor=0,x=28,ray::Integer=0,order=32,bits=256,
        tol=big"1e-30",atlas_tol=big"1e-36",kwargs...)
    g = inverse_monodromy(e,anchor,data;bits,kwargs...)
    t = -BigFloat(x)*im^mod(ray,4)
    A = Atlas(ODE(e),g;tol=atlas_tol,germ_tol=atlas_tol*big"1e-10",
              scale=one(BigFloat),kernel=PadeKernel(34,34))
    if t!=g.z
        r = cover!(A,Segment(g.z,t);tasks=1)
        iscovered(r) || error("PIV wave continuation stalled at $(length(A)) charts: $r")
    end
    return piv_waves(e,germ_at(A,t);bits,order,tol,ray)
end
