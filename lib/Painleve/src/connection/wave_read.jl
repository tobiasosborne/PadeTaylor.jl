# Invert the Fourier chart in the two local wave amplitudes at T.
# The same secant inclusion test as inverse_monodromy certifies the result.
function _invert_waves(residual,goal,order,bits,tol)
    R = Nemo.ArbField(bits)
    u = _mid.(goal)
    if ESTIMATED[]
        # Newton with the slopes of a low order, which are right to T^(-order/2)
        δ = R(exp2(BigFloat(-40)))
        centre(u,n) = _mid.(residual(u,n))
        slopes(u,n) = (v0 = centre(u,n); _mid.(_inv2(_frame((centre((u[1]+δ,u[2]),n) .- v0)./δ,(centre((u[1],u[2]+δ),n) .- v0)./δ))))
        for _ in 1:3
            u = _mid.(u .- _act(slopes(u,3),centre(u,3)))
        end
        J,before = slopes(u,4),Inf
        for _ in 1:30
            step = _act(J,residual(u,order))
            left = maximum(z->Float64(abs(_mid(z))),step)
            left<before || return _widen.(u,2 .* abs.(step))
            u,before = _mid.(u .- step),left
        end
        error("The waves do not settle. Increase |z|")
    end
    for n in (6,8,12,16,order,order,order)
        # Only the centre needs the final accuracy. The secants and
        # the Cauchy majorant include truncation at their own order.
        m = min(n,18)
        f(z) = residual(z,m)
        v0 = residual(u,n)
        δ = R(exp2(BigFloat(-min(max(20,2m+2),bits÷3))))
        J = _inv2(_frame((f((u[1]+δ,u[2])) .- v0)./δ,(f((u[1],u[2]+δ)) .- v0)./δ))
        all(isfinite,J) || error("Unresolved waves. Increase |z| or change the order")
        if n==order
            r = _inverse_check(f,u,v0,J,δ,R(1//65536),tol)
            !isnothing(r) && return _widen.(u,R(r))
        end
        u = _mid.(u .- _act(J,v0))
    end
    error("Inconclusive local wave inverse. Increase |z| or change the order")
end

export wave_stokes

"""
    wave_stokes(e, g::Germ; order=36, bits=256, tol=1e-30)

Read the Stokes multipliers of PI or PII directly at a distant
negative real point of the two-wave regime. Includes the input
germ error. No spectral transfer at the distant base point and
no transport back to the origin. See wave_read.md.
"""
function wave_stokes(e::Union{Equation{1},Equation{2}},g::Germ;order=36,bits=256,tol=big"1e-30")
    K,R = Nemo.AcbField(bits),Nemo.ArbField(bits)
    isreal(g.z) && real(g.z)<0 || throw(DomainError(g.z,"Use a negative real germ"))
    X = -R(real(g.z))
    q,v = _germ_boxes(K,g)
    i = K(im)
    p = _pi(q)
    quadratic = e isa Equation{1}
    if quadratic
        a = sqrt(X/6)
        w = sqrt(12a)
        T = 4w*X/5
        W = sqrt(w)*(q+a)
        V = (a/(2X)+(q+a)/(8X)-v)/sqrt(w)
        α = K(0)
    else
        T = 2X*sqrt(X)/3
        W = sqrt(sqrt(X))*q
        V = (q/(4X)-v)/sqrt(sqrt(X))
        α = K(only(parameters(e)))
    end
    amplitudes(y,z) = ((y-i*z)/2,(y+i*z)/2)
    goal = amplitudes(W,V)
    step = quadratic || !iszero(α) ? 2 : 1
    function residual((u,v),n)
        P = quadratic ? _pi_wave_rows(u,v,2n) : _wave_rows(u,v,α,step*n,step)
        y,z = _wave_tail(P,2u*v,K(T),step;quadratic,centered=true)
        return amplitudes(y,z) .- goal
    end
    U,V = _invert_waves(residual,goal,order,bits,tol)
    b = 2U*V
    abs(imag(b))<1//2 || throw(DomainError(b,"Outside the open wave strip"))
    φ = T-b*log(quadratic ? T : 3T/2)
    ψ = b*log(R(quadratic ? 60 : 8))+p/4
    h = 2sqrt(p)*exp(-p*b/2)
    a = h*U*exp(i*(ψ-φ))*Nemo.rgamma(1+i*b)
    c = h*V*exp(i*(φ-ψ))*Nemo.rgamma(1-i*b)
    d = exp(-2p*b)
    if quadratic
        a,c = i*a,i*c
        return (i*d,(i-c)/d,a,c,(i-a)/d)
    end
    return (-a,c,(2i*sinpi(α)+a-c)/d)
end
