# Absolute convergence and the two bounds are proved in blocks.md.
export gil_tau

function _partitions(n)
    out = Vector{Int}[]
    function add!(p,k,limit)
        if k == 0
            push!(out,copy(p))
        else
            for j in 1:min(limit,k)
                push!(p,j)
                add!(p,k-j,j)
                pop!(p)
            end
        end
    end
    add!(Int[],n,n)
    return out
end

function _box_weight(λ,μ,a,x)
    v = one(x)
    for (i,len) in enumerate(λ), j in 1:len
        leg = count(>=(j),λ)-i
        hook = len-j+leg+1
        other = i<=length(μ) ? μ[i] : 0
        cross = 2x+(leg+other-j+1)
        v *= prod(α+x+i-j for α in a)/(hook*cross)^2
    end
    return v
end

function _block(parts,a,x,t)
    w = zero(t)
    for j in reverse(eachindex(parts))
        v = zero(t)
        for k in 1:j, λ in parts[k], μ in parts[j+1-k]
            v += _box_weight(λ,μ,a,x)*_box_weight(μ,λ,a,-x)
        end
        w = t*w+v
    end
    return w
end

function _shift0(a,x)
    g = Nemo.gamma
    f = Nemo.rgamma
    return g(-1-2x)*g(-2x)*f(1+2x)*f(2+2x)*prod(g(1+α+x)*f(α-x) for α in a)
end

_shift_ratio(a,x) = prod((1+α+x)*(α-x-1) for α in a) /
                     ((1+2x)^2*(2+2x)^4*(3+2x)^2)

function _block_tail(a,σ,v,t,r,order,modes)
    R = parent(real(t))
    B = max(1,maximum(ceil(Int,Float64(abs(α)+abs(σ),RoundUp)) for α in a))
    gap = 1-2abs(real(σ))
    gap > 0 && !Nemo.contains_zero(σ) || throw(DomainError(σ,"Need 0 < |σ| and |Re σ| < 1/2"))
    δ = R(min(BigFloat(gap,RoundDown),BigFloat(2abs(σ),RoundDown)))
    root = ((1+B)/gap)^4
    Z = (abs(r[1])+abs(r[2]))*(abs(v)+abs(inv(v)))/root
    P = R(2)^(16+12B)*abs(t)/δ^6
    Q = 64root*abs(t)
    P < 1 && Q < 1 && Q^(2modes+3)*Z < 1 ||
        throw(DomainError(t,"Decrease |t| or increase modes for the absolute GIL tail"))
    inside = one(P)
    for j in 1:modes
        inside += 2Q^(j^2)*Z^j
    end
    outside = 2Q^((modes+1)^2)*Z^(modes+1)/(1-Q^(2modes+3)*Z)
    return (inside*P^(order+1)+outside)/(1-P)
end

"""
    gil_tau(theta, σ, s, t; bits=256, order=6, modes=2, turns=0)

Arb enclosure of the Gamayun–Iorgov–Lisovyy small-t Fourier sum
τ/C(σ), using the conventions of https://arxiv.org/abs/1302.1832 §4.
Pass (θ∗,θ⋆) for III′₁, (θ₀,θₜ,θ∗) for V, or (θ₀,θₜ,θ₁,θ∞) for VI.
Here θ for VI is half the exponent difference in `PVICharacter`.
`order` counts boxes in both partitions together and `modes` is the
largest absolute Fourier index. Works near zero in the nonresonant
strip |Re σ|<1/2. See blocks.md for the two infinite tails.
"""
function gil_tau(theta,σ,s,t;bits=256,order=6,modes=2,turns::Integer=0)
    order >= 0 && modes >= 0 || throw(ArgumentError("Use nonnegative cutoffs"))
    K = Nemo.AcbField(bits)
    θ = Tuple(K.(theta))
    σ,s,t = K(σ),K(s),K(t)
    ℓ = log(t)+2turns*K(im)*_pi(t)
    v = s*exp(2σ*ℓ)
    if length(θ)==4
        p,q,r,h = θ
        a = (q+p,q-p,r+h,r-h)
        prefactor = exp((σ^2-p^2-q^2)*ℓ+2q*r*log(1-t))
    elseif length(θ)==3
        p,q,r = θ
        a = (q+p,q-p,r)
        prefactor = exp(σ^2*ℓ-q*t)
    elseif length(θ)==2
        a = θ
        prefactor = exp(σ^2*ℓ-t/2)
    else
        throw(DimensionMismatch("Need two, three or four local parameters"))
    end
    shifts = (_shift0(a,σ),_shift0(a,-σ))
    tail = _block_tail(a,σ,v,t,shifts,order,modes)
    parts = _partitions.(0:order)
    total = _block(parts,a,σ,t)
    for (sign,r) in zip((1,-1),shifts)
        c = one(t)
        for j in 1:modes
            c *= r
            total += c*v^(sign*j)*t^(j^2)*_block(parts,a,σ+sign*j,t)
            r *= _shift_ratio(a,sign*σ+j-1)
        end
    end
    τ = prefactor*_widen(total,tail)
    isfinite(τ) || throw(DomainError(σ,"Singular or unresolved conformal-block sum"))
    return τ
end
