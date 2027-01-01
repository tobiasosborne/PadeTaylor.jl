# The polynomial identity, delay and majorant are in pv_waves.md.
export pv_wave_state

function _irregular_wave_rows(u,v,g,d,k,N;third=false)
    K = parent(u)
    R,Z = Nemo.polynomial_ring(K,"Z";cached=false)
    b,i = (third ? d/2-g-u*v : u*v),K(im)
    W,V,L,H,J,Y = ntuple(_->[zero(R) for n in 0:N+1],6)
    W[1] = v+u*Z^2
    coeff(n,j) = n<0 || abs(j)>n+1 ? zero(u) : Nemo.coeff(W[n+1],n+1+j)
    function lower(n,j)
        a = (n-2)//2+i*j*b
        return -2i*j*a*coeff(n-2,j)+a*(a-1)*coeff(n-4,j)
    end
    function products!(n)
        for j in -n-1:2:n+1
            q = coeff(n,j)
            f = i*j*q-((n-2)//2+i*j*b)*coeff(n-2,j)
            Nemo.setcoeff!(V[n+1],n+1+j,f)
            Nemo.setcoeff!(L[n+1],n+1+j,(1-j^2)*q+lower(n,j))
        end
        H[n+1] = _product_row(W,W,n)
        J[n+1] = _product_row(H,H,n)
        Y[n+1] = H[n+1]-_product_row(V,V,n)
    end
    function source(n)
        if third
            f = _product_row(V,V,n-1)-H[n]*K(1//2)-_product_row(W,L,n-1)
            n==1 && (f += g*Z^2)
            n>=2 && (f += d*W[n-1]*Z^2-_product_row(W,H,n-2))
            n>=3 && (f += (3k*H[n-2]-_product_row(W,V,n-3))*Z^2-J[n-2]*K(1//4))
            n>=4 && (f += k*_product_row(W,H,n-4)*Z^2-W[n-3]*Z^4*K(1//4))
            return f
        end
        f = n==1 ? g*Z^2 : n==3 ? d*Z^4 : zero(R)
        if n>=2
            f += _product_row(H,L,n-2)+_product_row(W,Y,n-2)
        end
        n>=3 && (f -= 2g*H[n-2]*Z^2)
        if n>=4
            f += _product_row(H,V,n-4)*Z^2-_product_row(W,J,n-4)+k*W[n-3]*Z^4
        end
        n>=5 && (f += g*J[n-4]*Z^2+d*H[n-4]*Z^4)
        return f
    end
    function fillrow!(n)
        F = source(n)
        for j in -n-1:2:n+1
            abs(j)==1 && continue
            Nemo.setcoeff!(W[n+1],n+1+j,(Nemo.coeff(F,n+1+j)-lower(n,j))/(1-j^2))
        end
    end
    products!(0)
    for n in 1:N
        fillrow!(n)
        if iseven(n)
            products!(n)
            if third
                fillrow!(n+1)
                products!(n+1)
            end
            G = source(n+2)
            f = lower(n+2,1)-Nemo.coeff(G,n+4)
            h = lower(n+2,-1)-Nemo.coeff(G,n+2)
            sign = third ? -1 : 1
            Nemo.setcoeff!(W[n+1],n+2,((2sign*u*v-i*n)*f-2sign*u^2*h)/n^2)
            Nemo.setcoeff!(W[n+1],n,((2sign*u*v+i*n)*h-2sign*v^2*f)/n^2)
        end
        products!(n)
    end
    pop!(W)
    return W
end

function _pv_bound(A,C,L,y,g,d,k,N,τ,H,vertical)
    # A,C,L are positive polynomials in the half order, y=Z/√τ.
    F = (1+y^2*A^2)*L+y*g+y^2*(A^3+A*C^2)+y^3*(d+2g*A^2)+
        y^4*(A^2*C+A^5+k*A)+y^5*(g*A^4+d*A^2)
    B = τ*sum((Nemo.coeff(F,j) for j in N+1:Nemo.degree(F));init=zero(τ))
    a,v = Nemo.evaluate(A,one(τ)),Nemo.evaluate(C,one(τ))
    vertical && return _irregular_vertical(a,v,B,g,d,k,τ,false)
    a^2<τ || throw(DomainError(τ,"Singular PV wave denominator"))
    ρ = 4H*B/(1-a^2/τ)
    w,r,s = a+ρ,v+ρ,inv(sqrt(τ))
    D = 1-w^2/τ
    D>0 || throw(DomainError(τ,"Singular PV wave denominator"))
    P = w^3+w*r^2+s*(d+g*w^2)+s^2*(w^2*r+w^5+k*w)+s^3*(g*w^4+d*w^2)
    Q = 3w^2+r^2+2w*r+2s*g*w+s^2*(2w*r+w^2+5w^4+k)+s^3*(4g*w^3+2d*w)
    4H*(Q/D+2w*P/(τ*D^2))<1 || throw(DomainError(τ,"Inconclusive PV wave tail"))
    return (ρ,)
end

# Majorize the rational oscillator on a unit tube. Every monomial
# in the numerator has degree at most five in W,V.
function _irregular_vertical(a,v,B,g,d,k,τ,third)
    M = 1+max(a,v)
    s = inv(sqrt(τ))
    if third
        D,J = 1-s*M,s
        Y = s*(g+3M^2/2)+s^2*(d*M+M^3)+s^3*((1+3k)*M^2+M^4/4)+s^4*(k*M^3+M/4)
    else
        D,J = 1-s^2*M^2,2s^2*M
        Y = s*g+2s^2*M^3+s^3*(d+2g*M^2)+s^4*(M^3+M^5+k*M)+s^5*(g*M^4+d*M^2)
    end
    D>0 || throw(DomainError(τ,"Singular vertical wave tube"))
    return B/(τ*D),Y*(5/(M*D)+J/D^2)
end

function _irregular_wave_sum(P,b,g,d,k,T;centered=false,third=false,balance=:auto)
    if ESTIMATED[]
        ((W,V),),e = _formal_waves((P,),b,1,T,1,centered)
        return _widen(W,e),_widen(V,e)
    end
    return _wave_transfer(T,b,1,centered,balance) do t,u
        _irregular_raw(P,b,g,d,k,t,centered,third,u)
    end
end
function _irregular_raw(P,b,g,d,k,T,centered,third,endpoint)
    i,N = parent(b)(im),length(P)-1
    τ,H,E,F = _wave_factors(T,b,1,N,(N-1)//2,centered,endpoint)
    R,Z = Nemo.polynomial_ring(parent(τ),"Z";cached=false)
    A,C,L = zero(R),zero(R),zero(R)
    W,V = zero(b),zero(b)
    for n in 0:N
        r,rmin = sqrt(T)^n,sqrt(τ)^n
        a = zero(τ)
        for j in -n-1:2:n+1
            p = Nemo.coeff(P[n+1],n+1+j)
            a += abs(p)*F[j+N+2]/rmin
            z = p*E[j+N+2]/r
            W += z
            V += z*(i*j-(n//2+i*j*b)/T)
        end
        m = n//2+(n+1)*abs(b)
        row = a*Z^n
        A += row
        C += row*((n+1)+Z^2*(m/τ))
        L += row*((1+(n+1)^2)+Z^2*(2(n+1)*m/τ)+Z^4*(m*(m+1)/τ^2))
    end
    bound = third ? _piii_bound : _pv_bound
    ρ = bound(A,C,L,Z*inv(sqrt(τ)),abs(g),abs(d),abs(k),N,τ,H,!isnothing(endpoint))
    return (W,V,ρ...)
end

# Horizontal evaluation reuses the same harmonic rows at every t.
function _prepare_irregular(e,u,v,order,branch=0,orientation=1)
    orientation in (-1,1) || throw(DomainError(orientation))
    K = parent(u)
    third = e isa Equation{3}
    if third
        c,ω,g,d,k = _piii_parameters(e,K,branch,orientation)
        b = d/2-g-u*v
    else
        α,β,γ,δ = K.(parameters(e))
        c,ω,b = K(1),orientation*sqrt(-δ/2),u*v
        Nemo.contains_zero(ω) && throw(DomainError(δ,"Need nonzero δ"))
        g,d,k = γ/(2ω),2*(α+β),4*(α-β)-K(1//4)
    end
    order>=1 || throw(DomainError(order))
    P = _irregular_wave_rows(u,v,g,d,k,2order;third)
    return (;P,b,g,d,k,third,c,ω)
end

function _irregular_state(w,T;balance=:auto)
    (;P,b,g,d,k,third,c,ω) = w
    real(T)>0 || (iszero(b) && !Nemo.contains_zero(T)) || throw(DomainError(T))
    W,V = _irregular_wave_sum(P,b,g,d,k,T;third,balance)
    y = W/sqrt(T)
    dy = ω*(V-W/(2T))/sqrt(T)
    return third ? (;z=T/ω,value=c*(1+y),derivative=c*dy) :
                   (;z=T/ω,value=(y+1)/(y-1),derivative=-2dy/(y-1)^2)
end

"""
    pv_wave_state(e, t, plus, minus; orientation=1, order=36, bits=256)

At z=t/ω, ω=orientation·√(−δ/2), Re(t)>0, enclose q and dq/dz on the oscillatory
PV end around −1. The two coefficients multiply exp(±iφ) in
√t (q+1)/(q−1), with φ=t−plus·minus log t.
"""
function pv_wave_state(e::Equation{5},t,plus,minus;orientation=1,order=36,bits=256,balance=:auto)
    K = Nemo.AcbField(bits)
    w = _prepare_irregular(e,K(plus),K(minus),order,0,orientation)
    return _irregular_state(w,K(t);balance)
end

export pv_waves

pv_wave_state(e::Equation{5},t,w;kwargs...) = pv_wave_state(e,t,w.plus,w.minus;orientation=w.orientation,kwargs...)

"""
    pv_waves(e, germ; orientation=1, order=32, bits=256, tol=1e-30)

Read both waves around q=−1 from a PV germ near the positive t ray.
The local inclusion uses the inherited germ error. See wave_read.md.
"""
function pv_waves(e::Equation{5},germ::Germ;orientation=1,order=32,bits=256,tol=big"1e-30")
    K = Nemo.AcbField(bits)
    α,β,γ,δ = K.(parameters(e))
    orientation in (-1,1) || throw(DomainError(orientation))
    ω = orientation*sqrt(-δ/2)
    T = ω*K(germ.z)
    real(T)>0 || throw(DomainError(T,"Use a germ near the positive t ray"))
    g,d,k = γ/(2ω),2*(α+β),4*(α-β)-K(1//4)
    q,v = _germ_boxes(K,germ)
    W = sqrt(T)*(q+1)/(q-1)
    V = W/(2T)-2sqrt(T)*v/(ω*(q-1)^2)
    i = K(im)
    amplitudes(y,z) = ((y-i*z)/2,(y+i*z)/2)
    goal = amplitudes(W,V)
    function residual((u,v),n)
        P = _irregular_wave_rows(u,v,g,d,k,2n)
        y,z = _irregular_wave_sum(P,u*v,g,d,k,T;centered=true)
        return amplitudes(y,z) .- goal
    end
    U,V = _invert_waves(residual,goal,order,bits,tol)
    b = U*V
    phase = i*(T-b*log(T))
    return (;plus=U*exp(-phase),minus=V*exp(phase),b,orientation)
end
