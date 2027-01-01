# The Jimbo–Miwa double point and the normal form for the quadratic
# residual are derived in pi_waves.md.
export pi_waves, pi_wave_state

"""
    pi_waves(s; ray=0, bits=256)

Two complex Fourier coefficients at the oscillatory PI end from the
five Stokes multipliers. With ω=exp(2πi ray/5), the chart describes
ω²q(−ω x) near −√(x/6). See `pi_wave_state`.
"""
function pi_waves(s;ray::Integer=0,bits=256)
    eltype(s)<:_AC || (s = map(Nemo.AcbField(bits),s))
    a,c = ntuple(j->s[mod1(j+2-2ray,5)],2)
    K,p = parent(a),_pi(a)
    i = K(im)
    ξ = 1+a*c
    real(ξ)>0 || !Nemo.contains_zero(imag(ξ)) ||
        throw(DomainError(ξ,"The wave logarithm meets its cut"))
    b = -log(ξ)/(2p)
    ψ = b*log(parent(p)(60))+p/4
    h = -i*exp(p*b/2)/(2sqrt(p))
    plus = a*h*exp(-i*ψ)*Nemo.gamma(1+i*b)
    minus = c*h*exp(i*ψ)*Nemo.gamma(1-i*b)
    return (;plus,minus,b,ray=mod(ray,5))
end

function _pi_wave_rows(u,v,N)
    K = parent(u)
    R,Z = Nemo.polynomial_ring(K,"Z";cached=false)
    b,i,χ = 2u*v,K(im),sqrt(K(6//5))
    P = [v+u*Z^2]
    coeff(n,k) = n<0 || abs(k)>n+1 ? zero(u) : Nemo.coeff(P[n+1],k+n+1)
    function forcing(n,k,square)
        a = (n-2)//2+i*k*b
        value = -2i*k*a*coeff(n-2,k)+(a*(a-1)+K(9//100))*coeff(n-4,k)-
                χ*Nemo.coeff(square,k+n+1)
        return n==3 && k==0 ? value+sqrt(K(30))/75 : value
    end
    function row(n)
        square = sum(P[j+1]*P[n-j] for j in 0:n-1)
        p = zero(R)
        for k in -n-1:2:n+1
            abs(k)==1 && continue
            Nemo.setcoeff!(p,k+n+1,forcing(n,k,square)/(k^2-1))
        end
        return p
    end
    for n in 1:N
        p = row(n)
        push!(P,p)
        isodd(n) && continue
        # The intermediate half row also depends on the two resonances.
        next = row(n+1)
        low = 2next*P[1]+sum(P[j+1]*P[n+2-j] for j in 1:n)
        f,g = forcing(n+2,1,low),forcing(n+2,-1,low)
        Nemo.setcoeff!(p,n+2,((2b-i*n)*f-4u^2*g)/n^2)
        Nemo.setcoeff!(p,n,((2b+i*n)*g-4v^2*f)/n^2)
    end
    return P
end

function _pi_wave_bound(a,v,χ,τ,B,H)
    r = sqrt(τ)
    C = 2χ*(a+2v)/3
    C < r || throw(DomainError(τ,"Singular PI normal form"))
    D,E = inv(1-C/r),1+C/r
    F = χ*a^2+9a/(100τ*r)+sqrt(30one(a))/(75τ)+B/r
    L = 2χ*a*C+9E/(100τ)+C/(2r)+4χ*F/3
    R = 4H*D*B
    4H*D*(L+2χ*r*E^2*R) < 1 ||
        throw(DomainError(τ,"Increase |z| or change the asymptotic order"))
    return E*R
end

"""
    pi_wave_state(x, waves; order=48, bits=256)

Enclosed q and dq/dz at z = −ω x for the PI solution selected by
`pi_waves`. Requires the residual and normal form bounds to pass.
"""
function pi_wave_state(x,waves;order=48,bits=256,balance=:auto)
    K = Nemo.AcbField(bits)
    X = K(x)
    a = sqrt(X/6)
    w = sqrt(12a)
    t = 4w*X/5
    u,v = K(waves.plus),K(waves.minus)
    real(X)>0 && (iszero(u*v) || real(t)>0) && order>=2 || throw(DomainError((x,order)))
    P = _pi_wave_rows(u,v,2order)
    ω = exp(2K(im)*_pi(u)*waves.ray/5)
    return _pi_read(X,P,2u*v,ω,balance)
end
function _pi_read(X,P,b,ω,balance)
    a = sqrt(X/6)
    w = sqrt(12a)
    W,V = _wave_tail(P,b,4w*X/5,2;quadratic=true,balance)
    y = W/sqrt(w)
    return (;z=-ω*X,value=(-a+y)/ω^2,derivative=(a/(2X)+y/(8X)-sqrt(w)*V)/ω^3)
end

function inverse_monodromy(e::Equation{1},z,data::NTuple{5,Any};
        ray=:auto,radius=48,order=48,bits=256,indices=nothing,kwargs...)
    K = Nemo.AcbField(bits)
    s = K.(data)
    for j in 1:5
        Nemo.contains_zero(1+s[j]*s[mod1(j+1,5)]+K(im)*s[mod1(j+3,5)]) ||
            throw(ArgumentError("Stokes data violate the PI five-column relation"))
    end
    isnothing(indices) && (indices = _regular_indices(e,s))
    A = pi_wave_atlas(s,z;ray,radius,order,bits)
    seed = germ_at(A,Complex{BigFloat}(z)).state
    return inverse_monodromy(e,z,monodromy_coordinates(e,s;indices);seed,bits,indices,kwargs...)
end

export tronquee_state

"""
    tronquee_state(e, z, s; ray=0, bank=:auto, order=48, bits=256)

Read a one-parameter PI or PII tronquée on a decay sector, including
its edges when the tail test succeeds. For ray zero the centres are
negative real (PI, s[1]=0) and positive real (PII, s[3]=0).
The array s lists the Stokes multipliers in the original marking.
Rotate the sector by 2π ray/n for n=5 or 3. Use an exact zero for the
vanishing multiplier. Either adjacent oscillator gives an independent
read at the centre, selected by bank=:upper or :lower. See sectors.md.
"""
function tronquee_state(e::Union{Equation{1},Equation{2}},z,s;
        ray::Integer=0,bank=:auto,order=48,bits=256)
    n = e isa Equation{1} ? 5 : 3
    K = Nemo.AcbField(bits)
    data = Tuple(K.(s))
    length(data)==n || throw(DimensionMismatch("Supply $n multipliers"))
    iszero(data[mod1((n==5 ? 1 : 3)-2ray,n)]) ||
        throw(DomainError(s,"The sector multiplier must vanish exactly"))
    ω(j) = exp(2K(im)*_pi(data[1])*mod(j,n)/n)
    X = (n==5 ? -K(z) : K(z))/ω(ray)
    bank===:auto && (bank = imag(X)<0 ? :lower : :upper)
    bank in (:upper,:lower) || throw(ArgumentError("Unknown bank"))
    j = mod(ray+(bank===:upper ? 1 : -1)*(n==5 ? 1 : -1),n)
    x = -K(z)/ω(j)
    return n==5 ? pi_wave_state(x,pi_waves(data;ray=j);order,bits) :
        pii_wave_state(e,x,pii_waves(data;ray=j);order,bits)
end
