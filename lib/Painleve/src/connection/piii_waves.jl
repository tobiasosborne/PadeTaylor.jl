# The polynomial oscillator at a nonzero equilibrium of PIII.
export piii_wave_state, piii_waves

function _piii_bound(A,C,L,y,g,d,k,N,τ,H)
    F = (1+y*A)*L+y*(g+C^2+A^2*(one(τ)/2))+y^2*(d*A+A^3)+
        y^3*(A*C+3k*A^2+A^4*(one(τ)/4))+y^4*(k*A^3+A*(one(τ)/4))
    B = τ*sum((Nemo.coeff(F,j) for j in N+1:Nemo.degree(F));init=zero(τ))
    a,v = Nemo.evaluate(A,one(τ)),Nemo.evaluate(C,one(τ))
    s = inv(sqrt(τ))
    M = a+v
    s*M<1 || throw(DomainError(τ,"Singular PIII normal form"))
    D,E = inv(1-s*M),1+s*M
    B /= 1-s*a
    ρ = 4H*D*B
    w,r = a+E*ρ,v+E*ρ
    den = 1-s*w
    den>0 || throw(DomainError(τ,"Singular PIII wave denominator"))
    P = (d+g)*w+w^3/2+w*r^2+s*(w*r+3k*w^2+w^4/4)+s^2*(k*w^3+w/4)
    Q = d+g+3w^2/2+r^2+2w*r+s*(w+r+6k*w+w^3)+s^2*(3k*w^2+one(τ)/4)
    Z = g+v^2+a^2/2+s*(P/den+B)
    J = (a+2v)*M+s*M/2+Z+E*(Q/den+s*P/den^2)
    4H*D*(J+3E^2*ρ/s)<1 || throw(DomainError(τ,"Inconclusive PIII wave tail"))
    return E*ρ
end

function _piii_parameters(e,K,branch)
    α,β,γ,δ = K.(parameters(e))
    Nemo.contains_zero(γ*δ) && throw(DomainError(e,"Need nonzero γ and δ"))
    c = K(im)^mod(branch,4)*sqrt(sqrt(-δ/γ))
    ω = 2sqrt(-γ*c^2)
    A,B = α*c/ω,β/(c*ω)
    return c,ω,A+B,3A+B,A
end

"""
    piii_wave_state(e,t,plus,minus; branch=0, order=36, bits=256)

At z=t/ω, t positive, ω=2√(−γc²), around c=i^branch (−δ/γ)^(1/4),
enclose q and dq/dz. The coefficients multiply exp(±iφ) in
√t (q/c−1). See piii_waves.md for the logarithmic phase.
"""
function piii_wave_state(e::Equation{3},t,plus,minus;branch=0,order=36,bits=256)
    K,R = Nemo.AcbField(bits),Nemo.ArbField(bits)
    T = R(t)
    T>0 && order>=1 || throw(DomainError((t,order)))
    c,ω,g,d,k = _piii_parameters(e,K,branch)
    u,v = K(plus),K(minus)
    P = _irregular_wave_rows(u,v,g,d,k,2order;third=true)
    W,V = _irregular_wave_sum(P,d/2-g-u*v,g,d,k,T;third=true)
    return (;z=T/ω,value=c*(1+W/sqrt(T)),derivative=c*ω*(V-W/(2T))/sqrt(T))
end

piii_wave_state(e::Equation{3},t,w;kwargs...) =
    piii_wave_state(e,t,w.plus,w.minus;branch=w.branch,kwargs...)

"""
    piii_waves(e,germ; branch=0,order=32,bits=256,tol=1e-30)

Read the two asymptotic parameters at a positive germ of the PIII
oscillator with positive frequency ω. Includes inherited germ error.
"""
function piii_waves(e::Equation{3},germ::Germ;branch=0,order=32,bits=256,tol=big"1e-30")
    K,R = Nemo.AcbField(bits),Nemo.ArbField(bits)
    c,ω,g,d,k = _piii_parameters(e,K,branch)
    iszero(imag(ω)) && real(ω)>0 && isreal(germ.z) && real(germ.z)>0 ||
        throw(DomainError(germ.z,"Use a positive real germ and ω>0"))
    T = real(ω)*R(real(germ.z))
    q,v = _germ_boxes(K,germ)
    W = sqrt(T)*(q/c-1)
    V = W/(2T)+sqrt(T)*v/(ω*c)
    i = K(im)
    amplitudes(y,z) = ((y-i*z)/2,(y+i*z)/2)
    goal = amplitudes(W,V)
    function residual((u,v),n)
        P = _irregular_wave_rows(u,v,g,d,k,2n;third=true)
        y,z = _irregular_wave_sum(P,d/2-g-u*v,g,d,k,T;third=true,centered=true)
        return amplitudes(y,z) .- goal
    end
    U,V = _invert_waves(residual,goal,order,bits,tol)
    b = d/2-g-U*V
    phase = i*(T-b*log(T))
    return (;plus=U*exp(-phase),minus=V*exp(phase),b,branch)
end
