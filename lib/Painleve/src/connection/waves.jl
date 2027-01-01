# The half-integer recurrence and the bent integration contour are
# derived in waves.md. The two leading harmonics are independent.
export pii_waves, pii_wave_state

"""
    pii_waves(s; ray=0, bits=256)

Two complex leading Fourier coefficients of the PII oscillator from
the multipliers s. The ray is z=−ω x, ω=exp(2πi ray/3), x>0.
The chosen logarithm requires 1+s₀s₁ off the negative real axis
after rotating the marking. See waves.md for the connection formula.
"""
function pii_waves(s;ray::Integer=0,bits=256)
    eltype(s)<:_AC || (s = map(Nemo.AcbField(bits),s))
    a,c = ntuple(j->s[mod1(j-2ray,3)],2)
    K,p = parent(a),_pi(a)
    i = K(im)
    ξ = 1+a*c
    real(ξ)>0 || !Nemo.contains_zero(imag(ξ)) ||
        throw(DomainError(ξ,"The wave logarithm meets its cut"))
    b = -log(ξ)/(2p)
    ψ = 3b*log(parent(p)(2))+p/4
    h = exp(p*b/2)/(2sqrt(p))
    plus = -a*h*exp(-i*ψ)*Nemo.gamma(1+i*b)
    minus = c*h*exp(i*ψ)*Nemo.gamma(1-i*b)
    return (;plus,minus,b,ray=mod(ray,3))
end

function _wave_rows(u,v,α,N,step)
    K = parent(u)
    R,Z = Nemo.polynomial_ring(K,"Z";cached=false)
    b,i = 2u*v,K(im)
    P = [v+u*Z^2]
    S = [P[1]^2]
    shift(n) = 2÷step*n+1
    coeff(n,k) = n<0 || abs(k)>shift(n) ? zero(u) : Nemo.coeff(P[n+1],k+shift(n))
    function forcing(n,k,cube)
        a = (n-step)//step+i*k*b
        return -2i*k*a*coeff(n-step,k)+(a*(a-1)+K(5//36))*coeff(n-2step,k)-
            4Nemo.coeff(cube,k+shift(n))/3
    end
    for n in 1:N
        if n<step
            p = α*sqrt(K(2//3))*Z^2
        else
            cube = sum(S[j+1]*P[n-step-j+1] for j in 0:n-step)
            p = zero(R)
            for k in -shift(n):2:shift(n)
                abs(k)==1 && continue
                Nemo.setcoeff!(p,k+shift(n),forcing(n,k,cube)/(k^2-1))
            end
        end
        push!(P,p)
        inner = sum((P[j+1]*P[n-j+1] for j in 1:n-1);init=zero(R))
        if n%step==0
            low = inner+2p*P[1]
            cubic = low*P[1]+sum(S[j+1]*P[n-j+1] for j in 0:n-1)
            f,g = forcing(n+step,1,cubic),forcing(n+step,-1,cubic)
            m = n÷step
            plus = ((2b-2i*m)*f-4u^2*g)/(4m^2)
            minus = ((2b+2i*m)*g-4v^2*f)/(4m^2)
            Nemo.setcoeff!(p,shift(n)+1,plus)
            Nemo.setcoeff!(p,shift(n)-1,minus)
        end
        push!(S,inner+2p*P[1])
    end
    return P
end

# Common translated contour of all five oscillators.
function _wave_contour(T,b,λ)
    S = real(T)
    τ = S-abs(b)
    δ = (abs(imag(T))+abs(b))/abs(T)
    τ>0 && δ<1 || throw(DomainError(T,"Too close to the edge of the wave chart"))
    κ = -abs(b)*log1p(-δ)
    λ>abs(imag(b)) || throw(DomainError(b,"Insufficient decay order"))
    H = (S+abs(b))/(τ*(λ-abs(imag(b))))
    return τ,κ,H
end

function _wave_tail(P,b,T,step;quadratic=false,centered=false)
    K = parent(b)
    i,N = K(im),length(P)-1
    φ = centered ? zero(b) : T-b*log(quadratic ? T : 3T/2)
    S = real(T)
    λ = (N+1-step)//step
    if iszero(b) && 2S<abs(T) && λ>1
        # The horizontal half-line also works at and a little
        # beyond the boundary Re T=0. See sectors.md.
        r = sqrt(1+min(S,zero(S))/abs(T))
        r>0 || throw(DomainError(T))
        τ,κ,weight = r*abs(T),zero(S),sqrt(_pi(T)/(2*(λ-1)))/r
    else
        τ,κ,weight = _wave_contour(T,b,λ)
    end
    W,V = zero(b),zero(b)
    A = [zero(S) for _ in 0:N]
    h = 2÷step
    E = [exp(i*k*φ) for k in -h*N-1:h*N+1]
    F = [abs(E[k+h*N+2])*exp(abs(k)*κ) for k in -h*N-1:h*N+1]
    for n in 0:N
        m = n//step
        r = sqrt(T)^(h*n)
        rmin = sqrt(τ)^(h*n)
        for k in -h*n-1:2:h*n+1
            a = Nemo.coeff(P[n+1],k+h*n+1)
            A[n+1] += abs(a)*F[k+h*N+2]/rmin
            term = a*E[k+h*N+2]/r
            W += term
            V += term*(i*k-(m+i*k*b)/T)
        end
    end
    M(n) = n//step+(h*n+1)*abs(b)
    B = sum(2*(h*n+1)*M(n)*A[n+1] for n in N+1-step:N)
    potential = quadratic ? 9//100 : 5//36
    for n in max(0,N+1-2step):N
        B += (M(n)*M(n+step)+potential)*A[n+1]/τ
    end
    suffix = reverse(cumsum(reverse(A)))
    if quadratic
        Vbound = sum((h*n+1+M(n)/τ)*A[n+1] for n in 0:N)
        χ = sqrt(one(S)*6/5)
        B += χ*sqrt(τ)*sum(A[j+1]*suffix[N-j+1] for j in 0:N)
        err = _pi_wave_bound(sum(A),Vbound,χ,τ,B,weight)
        return _widen(W,err),_widen(V,err)
    end
    for j in 0:N, k in 0:N
        B += 4A[j+1]*A[k+1]*suffix[max(N+1-step-j-k,0)+1]/3
    end
    B *= weight
    2weight*(4*(sum(A)+2B)^2+5/(36τ)) < 1 ||
        throw(DomainError(T,"Increase |z| or change the asymptotic order"))
    return _widen(W,2B),_widen(V,2B)
end

"""
    pii_wave_state(e, x, waves; order=48, bits=256)

Enclosed q and dq/dz at z = −ω x, |arg x| < π/3, with the two complex Fourier
coefficients of `pii_waves`. The tail includes the inhomogeneous term.
"""
function pii_wave_state(e::Equation{2},x,waves;order=48,bits=256)
    K = Nemo.AcbField(bits)
    X = K(x)
    u,v = K(waves.plus),K(waves.minus)
    real(X)>0 && (iszero(u*v) || real(X*sqrt(X))>0) && order>=1 || throw(DomainError((x,order)))
    α = K(only(parameters(e)))
    step = iszero(α) ? 1 : 2
    P = _wave_rows(u,v,α,step*order,step)
    W,V = _wave_tail(P,2u*v,2X*sqrt(X)/3,step)
    root = sqrt(sqrt(X))
    ω = exp(2K(im)*_pi(u)*waves.ray/3)
    return (;z=-ω*X,value=W/(root*ω),derivative=ω*(W/(4X*root)-root*V))
end

export pii_wave_atlas, pi_wave_atlas

"""
    pii_wave_atlas(e, data, z; ray=:auto, radius=48, order=48, bits=256, ...)
    pi_wave_atlas(data, z; ray=:auto, radius=48, order=48, bits=256, ...)

Start from the Stokes multipliers, certify the wave state near
−ω radius, then cover the segment to z with a pole-bearing atlas.
By default try the rotated rays in order until the wave logarithm
and residual tests succeed. Use an integer ray to fix the path. The atlas has the
usual continuation estimates. For a certified local inverse in the
bulk use `inverse_monodromy(e,z,data;ray)` on the full tuple.
"""
pii_wave_atlas(e::Equation{2},data,z;kwargs...) = _wave_atlas(e,data,z;kwargs...)
pi_wave_atlas(data,z;kwargs...) = _wave_atlas(PI(),data,z;kwargs...)

function _wave_atlas(e,data,z;ray=:auto,radius=48,order=48,bits=256,
        tol=big"1e-24",germ_tol=tol*big"1e-10",kernel=PadeKernel(30,30),maxcharts=10000)
    n = e isa Equation{1} ? 5 : 3
    length(data)==n || throw(DimensionMismatch("Supply $n multipliers"))
    K = Nemo.AcbField(bits)
    function seed(j)
        w = e isa Equation{1} ? pi_waves(K.(data);ray=j) : pii_waves(K.(data);ray=j)
        ω = exp(2K(im)*_pi(w.plus)*w.ray/n)
        start = _ordinary(-K(radius)*ω)
        # Evaluate at the represented centre, including the small rotation
        # error in the high precision germ.
        x = -K(start)/ω
        f = e isa Equation{1} ? pi_wave_state(x,w;order,bits) : pii_wave_state(e,x,w;order,bits)
        return _enclosed_germ(start,f)
    end
    local g
    if ray === :auto
        for j in 0:n-1
            try
                g = seed(j)
                break
            catch err
                err isa DomainError && j<n-1 || rethrow()
            end
        end
    else
        g = seed(ray)
    end
    start = g.z
    A = Atlas(ODE(e),g;tol,germ_tol,kernel,scale=one(BigFloat))
    if z!=start
        r = cover!(A,Segment(start,Complex{BigFloat}(z));maxcharts,tasks=1)
        iscovered(r) || error("Wave continuation stalled at $(length(A)) charts: $r")
    end
    return A
end

# On the cubic or pentagon, solving for the other shears divides
# by 1+a*c. Retain the usual coordinates unless that divides by zero.
function _regular_indices(e,s)
    i,j = _indices(e)
    !Nemo.contains_zero(1+s[i]*s[j]) && return i,j
    for t in eachindex(s)
        k = mod1(t+1,length(s))
        !Nemo.contains_zero(1+s[t]*s[k]) && return t,k
    end
    throw(DomainError(s,"No resolved adjacent coordinate pair"))
end

function inverse_monodromy(e::Equation{2},z,data::Tuple{Any,Any,Any};
        ray=:auto,radius=48,order=48,bits=256,indices=nothing,kwargs...)
    K = Nemo.AcbField(bits)
    s = K.(data)
    # A full set supplies both a starting solution and two local
    # coordinates. Reject triples that cannot lie on this cubic.
    Nemo.contains_zero(sum(s)+prod(s)-2K(im)*sinpi(K(only(parameters(e))))) ||
        throw(ArgumentError("Stokes data violate the PII cubic"))
    isnothing(indices) && (indices = _regular_indices(e,s))
    A = pii_wave_atlas(e,s,z;ray,radius,order,bits)
    seed = germ_at(A,Complex{BigFloat}(z)).state
    return inverse_monodromy(e,z,monodromy_coordinates(e,s;indices);seed,bits,indices,kwargs...)
end
