export stokes

# Bring a ray to λ=1 without crossing zero. The subdivision follows the
# supplied lift of arg λ. A clockwise path undoes a positive turn.
function _inward(P, poles, λ, y, angle; degree)
    isempty(poles) && return _act(_transfer(P,poles,λ,zero(λ);degree),y)
    n = ceil(Int,6abs(angle))
    for j in n:-1:0
        z = j == 0 ? one(λ) : exp(parent(λ)(im)*_pi(λ)*(angle*j/n))
        y = _act(_transfer(P,poles,λ,z;degree),y)
        λ = z
    end
    return y
end

function _multipliers(cols)
    s = ntuple(length(cols)-2) do i
        a, b, c = cols[i:i+2]
        _wedge(a,c)/_wedge(a,b)
    end
    all(isfinite,s) || error("Unresolved Stokes basis. Increase precision or choose another germ.")
    return s
end

# Flaschka–Newell, σ₁ gauge. The deformation matrix is [-iλ u; u iλ].
function _stokes(e::Equation{2}, z,u,v; bits,degree,kwargs...)
    K = parent(z)
    i, o, α = K(im), zero(z), K(only(parameters(e)))
    C = [_sl(-4i,o,o), _sl(o,4u,4u), _sl(-i*(z+2u^2),2i*v,-2i*v), _sl(o,-α,-α)]
    b = [-4i,o,-i*z,o]
    chart = _exterior(C,[one(z)],b;bits,kwargs...)
    P = reverse(C[1:3])
    poles = iszero(α) ? () : ((o,C[4],nothing),)
    cols = map(-1:3) do j
        angle = (2j-1)//6
        λ, y, _ = _recessive(chart,angle,iseven(j) ? 1 : -1)
        _inward(P,poles,λ,y,angle;degree)
    end
    return _multipliers(cols)
end

# Jimbo–Miwa, B=[0 λ+2u; 1 0]. At λ=s² change frame by
# diag(√s,1/√s)[1 1; 1 -1]. Return to λ before the first finite step.
function _stokes(::Equation{1}, z,u,v; bits,degree,kwargs...)
    o, a = zero(z), one(z)
    k = z+2u^2
    P = [_sl(-v,k,-2u),_sl(o,2u,2a),_sl(o,2a,o)]
    C = [_sl(4a,o,o),_sl(o,o,o),_sl(o,-4u,4u),_sl(o,-2v,-2v),
         _sl(k,-k,k),_sl(o,-a/2,-a/2)]
    chart = _exterior(C,[a],[4a,o,o,o,z,o];bits,kwargs...)
    cols = map(-1:5) do j
        s, (p,q), logs = _recessive(chart,j//5,iseven(j) ? -1 : 1)
        f = exp(logs/2)
        _act(_transfer(P,(),s^2,o;degree),(f*(p+q),(p-q)/f))
    end
    return _multipliers(cols)
end

"""
    stokes(e, z, (u,v); bits=256, error=0, radius, order, degree)
    stokes(e, germ; ...)
    stokes(e, atlas, z; ...)

Enclosed Stokes multipliers of a Painlevé I, II or IV germ in the direct
coordinate. Results are complex Arb boxes. `error` bounds both inputs
in absolute value (or supply a pair). With an atlas the bounds are
conditional on the estimated error of its germ. For `pi_tritronquee`,
reflect the independent variable and negate the derivative first.

Number rays j starting at zero. Return the coefficient of column j in
column j+1 in the basis (j−1,j), all columns recessive with unit formal
normalization. For PI the rays in √λ have arguments jπ/5. For PII the
rays in λ have arguments (2j−1)π/6 and the three multipliers repeat by
symmetry. For PIV the rays have argument jπ/2 and the return value contains
both the `multipliers` (gauge Q₁₂=1) and invariant adjacent `products`. Increase `radius` and `order` for large germs. `degree` is the
Taylor order for finite steps. See src/connection/bounds.md.
"""
function stokes(e::Equation, z::Number, (u,v); bits=256, error=0,
                degree=max(96,cld(bits,2)), kwargs...)
    K = Nemo.AcbField(bits)
    R = parent(real(K(0)))
    δ, ε = error isa Number ? (error,error) : error
    a, b = _widen(K(u),R(δ)), _widen(K(v),R(ε))
    return _stokes(e,K(z),a,b;bits,degree,kwargs...)
end

function stokes(e::Equation, g::Germ; kwargs...)
    err = g.error isa AbstractMatrix ? Tuple(sum(abs,row) for row in eachrow(g.error)) : g.error
    return stokes(e,g.z,g.state;error=err,kwargs...)
end
stokes(e::Equation,A::Atlas,z::Number;kwargs...) =
    stokes(e,germ_at(A.problem,A[owner(A,z)],z);kwargs...)

# PIV: A = (λ+z)σ₃ + Q + R/λ and B = λσ₃ + Q. The gauge Q₁₂=1
# changes with z. The four cyclic neighbouring products remove that gauge.
function _stokes(e::Equation{4}, z,u,v; bits,degree,kwargs...)
    K = parent(z)
    α, β = K.(parameters(e))
    o, f = zero(z), one(z)
    m = -(α+1)/2
    a = (v-u^2-2z*u)/4
    R = _sl(a,-u/2,2*(a^2+β/8)/u)
    C = [_sl(f,o,o),_sl(z,f,2*(m-a)),R]
    chart = _exterior(C,[f],[f,z,m];bits,kwargs...)
    cols = map(-1:4) do j
        angle = j//2
        λ, y, _ = _recessive(chart,angle,iseven(j) ? -1 : 1)
        _inward(reverse(C[1:2]),((o,R,nothing),),λ,y,angle;degree)
    end
    s = _multipliers(cols)
    return (; multipliers=s, products=ntuple(j -> s[j]*s[mod1(j+1,4)],4))
end

export ablowitz_segur_connection

"""
    ablowitz_segur_connection(k; bits=256)

Connect the real PII(0) Airy amplitude at +∞ to the oscillation at −∞,
in Arb arithmetic. For 0 < |k| < 1 and x positive the leading term of
q(−x) is d x^(-1/4) cos(2x^(3/2)/3 − 3d² log(x)/4 + phase).
The boxes enclose the *parameters*, not the asymptotic remainder.
Equations (1.5–6) of https://arxiv.org/abs/1611.05285.
"""
function ablowitz_segur_connection(k; bits=256)
    R = Nemo.ArbField(bits)
    K = Nemo.AcbField(bits)
    a = R(k)
    0 < abs(a) < 1 || throw(DomainError(k, "Need 0 < |k| < 1"))
    p = Nemo.const_pi(R)
    d2 = -log1p(-a^2)/p
    shift = a > 0 ? p/4 : -3p/4
    phase = -3d2*log(R(2))/2 + imag(Nemo.lgamma(K(0)+K(im)*d2/2)) + shift
    return (; d=sqrt(d2), phase)
end

export clarkson_mcleod

"""
    clarkson_mcleod(data)

Recover the two Gaussian amplitudes of the reducible Clarkson–McLeod
family of PIV(1,0) from `stokes` in the gauge used here. The data must
be known to be on the Riccati locus. An unresolved critical denominator
returns `nothing` for the left amplitude. At the exact critical value
κ=1/√π the left leading term is −2z.
"""
function clarkson_mcleod(data)
    a,b,c,d = data.multipliers
    Nemo.contains_zero(b) && Nemo.contains_zero(d) ||
        throw(DomainError(data,"Off the reducible PIV(1,0) locus"))
    r = a/c
    κ = (1+r)/sqrt(_pi(a))
    isfinite(κ) || throw(DomainError(data,"Unresolved spectral ratio"))
    return (;right=κ,left=Nemo.contains_zero(r) ? nothing : -κ/r)
end

stokes(e::Equation,u::Transcendent,z::Number;kwargs...) = stokes(e,atlas(u),z;kwargs...)
