# A finite traverse of the log cover from a contracting spiral to
# an ordinary bank. Work with the logarithm of the ratio to the
# leading monomial, restarting that logarithm at zero on every disc.
export critical_angular_state

function _angular_tube(c,x,y,v,r)
    α,β,γ,δ = c.params
    p,q = _xpower(c),1-c.exponent
    b = one(r)/128
    for _ in 1:10
        a = r*(abs(v)+b)
        X = x*exp(_widen(zero(x),abs(p)*r+a))
        Y = y*exp(_widen(zero(y),abs(q)*r+a))
        w = _widen(c.exponent+v,b)
        if c.equation isa Equation{3}
            G = α*X+β*Y+γ*X^2+δ*Y^2
        elseif c.equation isa Equation{5}
            u = 1+X
            Nemo.contains_zero(u) && return nothing
            G = X*w^2/(2u)+X*(α*u+β/u)+γ*Y*u+δ*Y^2*u*(u+1)
        else
            z = x*y*exp(_widen(zero(x),r))
            any(Nemo.contains_zero,(X-1,1-Y,1-z)) && return nothing
            J = α*X+β*Y+γ*X*(z-1)/(X-1)^2+δ*Y*(z-1)/(1-Y)^2
            G = (Y/(1-Y)+X/(X-1))*w^2/2+(z/(1-z)-Y/(1-Y))*w+
                (X-1)*(1-Y)*J/(1-z)^2
        end
        B = r*abs(G)
        isfinite(B) || return nothing
        B < b && return a,b
        b = parent(r)(BigFloat(5B/4,RoundUp))
    end
    return nothing
end

function _angular_step(c,x,y,v,h,order,bounds)
    K = parent(x)
    ring,_ = Nemo.polynomial_ring(K,"s";cached=false)
    α,β,γ,δ = c.params
    p,q = _xpower(c),1-c.exponent
    X,Y,V,T,F = ring(x),ring(y),ring(v),ring(x*y),zero(ring)
    Q,R,S = zero(ring),zero(ring),zero(ring)
    for n in 1:order
        mul(a,b) = Nemo.mullow(a,b,n)
        term(a) = Nemo.coeff(a,n-1)
        function reciprocal!(P,U)
            a = (isone(n) ? one(x) : -term(mul(P,U)))/Nemo.coeff(U,0)
            Nemo.setcoeff!(P,n-1,a)
            return P
        end
        w = V+c.exponent
        if c.equation isa Equation{3}
            G = α*X+β*Y+γ*mul(X,X)+δ*mul(Y,Y)
        elseif c.equation isa Equation{5}
            u = 1+X
            Nemo.contains_zero(u) && return nothing
            reciprocal!(Q,u)
            G = mul(mul(X,Q),mul(w,w))*K(1//2)+mul(X,α*u+β*Q)+γ*mul(Y,u)+δ*mul(mul(Y,Y),mul(u,u+1))
        else
            reciprocal!(Q,1-X)
            reciprocal!(R,1-Y)
            reciprocal!(S,1-T)
            J = α*X+β*Y+γ*mul(mul(X,T-1),mul(Q,Q))+δ*mul(mul(Y,T-1),mul(R,R))
            G = mul(mul(Y,R)-mul(X,Q),mul(w,w))*K(1//2)+mul(mul(T,S)-mul(Y,R),w)+
                mul(mul(mul(X-1,1-Y),mul(S,S)),J)
        end
        Nemo.setcoeff!(F,n,term(V)/n)
        Nemo.setcoeff!(X,n,term(mul(X,V+p))/n)
        Nemo.setcoeff!(Y,n,term(mul(Y,q-V))/n)
        Nemo.setcoeff!(T,n,term(T)/n)
        Nemo.setcoeff!(V,n,term(G)/n)
    end
    tail = parent(real(x))(5)^(-order)/4
    f = _widen(Nemo.evaluate(F,h),bounds[1]*tail)
    w = _widen(Nemo.evaluate(V,h),bounds[2]*tail)
    return x*exp(p*h+f),y*exp(q*h-f),w
end

"""
    critical_angular_state(c, t; from, turns=0, order=nothing, steps=84)

Transport the validated power chart from a lift where its two variables
are small to a requested bank of the same punctured disc. Both `from`
and `turns` are integer winding numbers. Return the value, offset,
derivative, logarithmic derivative t*q′ and number of Taylor discs.
Requires a regular path in the ratio coordinates.
"""
function critical_angular_state(c::CriticalChart,t;from::Integer,turns::Integer=0,
        order=nothing,steps=84)
    steps>1 || throw(DomainError(steps))
    K,ρ = parent(c.exponent),c.exponent
    z = K(t)
    a = critical_state(c,t;turns=from,order)
    x = c.equation isa Equation{3} ? a.offset*z : a.offset
    y,v = z/a.offset,a.scaled_derivative/a.offset-ρ
    left = abs(big(turns)-from)//1
    dir = sign(big(turns)-from)*2K(im)*_pi(z)
    panels = 0
    d = 1//big(32)
    while left>0
        d = min(2d,left)
        while true
            h = dir*K(d)
            b = _angular_tube(c,x,y,v,5abs(h))
            if !isnothing(b)
                x,y,v = _angular_step(c,x,y,v,h,steps,b)
                break
            end
            d /= 2
            d > 1//2^20 || throw(DomainError(t,"Cannot validate this angular path"))
        end
        left -= d
        panels += 1
        panels <= 4096 || throw(DomainError(t,"Too many angular discs"))
    end
    X = c.equation isa Equation{3} ? x/z : x
    value = c.equation isa Equation{5} ? 1+X : X
    scaled = X*(ρ+v)
    return (;value,offset=X,derivative=scaled/z,scaled_derivative=scaled,panels)
end
