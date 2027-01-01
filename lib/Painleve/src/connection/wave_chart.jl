export WaveTail

"""
    WaveTail(e, data; order=48, bits=256, kwargs...)

A maker from Stokes or monodromy data, or directly from a pair of
waves (the result of `pi_waves`, `pii_waves`, `piii_waves`, `piv_waves`
or `pv_waves`). Extra options such as ray, branch and orientation go
to the corresponding inverse if the amplitudes have not been supplied.
Precompute the Fourier polynomials once. `makechart(m,ODE(e),z;tol)`
reads in the physical coordinate and requires an accepted anchor z.
The domain tests the enclosure at every point. The asymptotic strip
extends to infinity in exact arithmetic, subject to the order and
amplitude conditions in waves.md. At finite precision the error
also includes the uncertainty of the phase and the input parameters.
"""
struct WaveTail{E,W,F} <: Maker
    equation::E
    waves::W
    evaluate::F
    order::Int
end

function WaveTail(e::Equation{N,Direct},data;order=48,bits=256,kwargs...) where N
    N in 1:5 && order>=2 || throw(DomainError((N,order)))
    w = if hasproperty(data,:plus) && hasproperty(data,:minus)
        isempty(kwargs) || throw(ArgumentError("Supply the rotation with the waves"))
        data
    elseif N==1
        pi_waves(data;bits,kwargs...)
    elseif N==2
        pii_waves(data;bits,kwargs...)
    elseif N==3
        piii_waves(e,data;bits,kwargs...)
    elseif N==4
        piv_waves(e,data;bits,kwargs...)
    else
        pv_waves(e,data;bits,kwargs...)
    end
    K = Nemo.AcbField(bits)
    u,v = K(w.plus),K(w.minus)
    read = _wave_evaluator(e,w,K,u,v,order)
    return WaveTail(e,w,read,order)
end

function _wave_evaluator(e::Union{Equation{1},Equation{2}},w,K,u,v,n)
    first = e isa Equation{1}
    ω = exp(2K(im)*_pi(u)*w.ray/(first ? 5 : 3))
    α = first ? K(0) : K(only(parameters(e)))
    step = !first && iszero(α) ? 1 : 2
    P = first ? _pi_wave_rows(u,v,2n) : _wave_rows(u,v,α,step*n,step)
    b = 2u*v
    return function read(z)
        X = -K(z)/ω
        real(X)>0 && (iszero(b) || real(X*(first ? sqrt(sqrt(X)) : sqrt(X)))>0) ||
            throw(DomainError(z,"Outside the marked wave ray"))
        return first ? _pi_read(X,P,b,ω,:auto) : _pii_read(X,P,b,step,ω,:auto)
    end
end

function _wave_evaluator(e::Union{Equation{3},Equation{5}},w,K,u,v,n)
    f = _prepare_irregular(e,u,v,n,get(w,:branch,0),w.orientation)
    return z->_irregular_state(f,f.ω*K(z))
end

function _wave_evaluator(e::Equation{4},w,K,u,v,n)
    α,β = K.(parameters(e))
    ω = K(im)^mod(w.ray,4)
    θ = sqrt(-β/8)
    a = sqrt(parent(real(u))(3))
    c = a*sqrt(a)/2
    d = ntuple(j->sqrt(a)*(4θ-K(2//3)+(3-2j)*K(im)*2α*ω^2/a)/4,2)
    P,b = _piv_wave_rows(u,v,c,d,2n)
    return function read(z)
        X = -K(z)/ω
        real(X)>0 && (iszero(b) || real(X^2)>0) || throw(DomainError(z))
        return _piv_read(X,P,b,c,d,a,θ,ω,:auto)
    end
end

struct _WaveSum{M} <: Approximant
    maker::M
end
struct _WaveDomain{M,T}
    maker::M
    tol::T
    state::Bool
end
function _wave_read(m::WaveTail,z)
    a = m.evaluate(z)
    y = _ordinary(a.value)
    δ = BigFloat(abs(a.value-parent(a.value)(y)),RoundUp)
    isfinite(δ) || throw(DomainError(z,"Unresolved wave read"))
    return y,δ
end
function Base.in(z::Number,d::_WaveDomain)
    isfinite(z) && !iszero(z) || return false
    try
        err = d.state ? germ_at(d.maker,z).error : last(_wave_read(d.maker,z))
        return err<=d.tol
    catch ex
        ex isa DomainError || rethrow()
        return false
    end
end
PadeTaylor.germ_at(m::WaveTail,z::Number) = _enclosed_germ(z,m.evaluate(Complex{BigFloat}(z)))
PadeTaylor.enclose_state(a::_WaveSum,z) = ((;value,derivative)=a.maker.evaluate(z); (value,derivative))
PadeTaylor.enclosure(a::_WaveSum,z) = a.maker.evaluate(z).value
(a::_WaveSum)(z) = first(_wave_read(a.maker,z))
PadeTaylor.singularities(::_WaveSum) = ()
const _WaveChart = Chart{<:PadeTaylor.Composed,<:_WaveSum}
PadeTaylor.enclosure(c::_WaveChart,z) = enclosure(c.approximant,z)
PadeTaylor.enclose_state(c::_WaveChart,z) = enclose_state(c.approximant,z)
PadeTaylor.error_at(c::_WaveChart,z) = last(_wave_read(c.approximant.maker,z))
PadeTaylor.chordal_error_at(c::_WaveChart,z,s=1) = min(s,error_at(c,z))
function PadeTaylor.germ_at(eq::ODE{2},c::_WaveChart,z;sheet=c.sheet)
    g = germ_at(c.approximant.maker,z)
    return Germ(g.z,g.state;error=g.error,sheet)
end
function PadeTaylor.makechart(m::WaveTail,eq::ODE{2},z::Number;
        tol=1e-10,germ_tol=tol/100,sheet=1)
    eq.rhs.f==m.equation || throw(ArgumentError("Wave parameters belong to another equation"))
    d = _WaveDomain(m,tol,false)
    z in d || throw(PadeTaylor.KernelFailure("The anchor misses the wave chart or its tolerance"))
    φ = Affine(0,inv(abs(Complex{BigFloat}(z)))) ∘ Inversion()
    estimate = t->last(_wave_read(m,from_local(φ,t)))
    return Chart(φ,_WaveSum(m);domain=d,germ_domain=_WaveDomain(m,germ_tol,true),
        profile=ErrorProfile(estimate;tol,germ_tol),sheet,provenance=(;maker=m,anchor=z))
end
