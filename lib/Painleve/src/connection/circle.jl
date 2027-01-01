# Finite-section starting values for the certified PIV inverse.
# See circle.md for the jump convention and the two Laurent coefficients.
function _piv_circle_seed(e,z,data;radius=3.5,degree=36)
    α,β = ComplexF64.(parameters(e))
    m,θ = -(α+1)/2,sqrt(-β/8)
    !iszero(θ) && abs(sinpi(2θ)) < 1e-10 &&
        throw(DomainError(θ,"Resonant PIV exponent. Supply a local seed"))
    s = map(t->ComplexF64(_ordinary(t)),data.multipliers)
    o,f = zero(m),one(m)
    B = _eye(f)
    frames = map(1:4) do j
        J = isodd(j) ? (f,o,-s[j],f) : (f,-s[j],o,f)
        B = _mul(J,B)
    end
    d = exp(2π*im*m)
    M = _mul((d,o,o,inv(d)),B)
    # Right multiplication by exp(−iϕL) removes the monodromy at zero.
    C = M .- cospi(2θ).*_eye(f)
    n = 8degree
    x = ComplexF64(z)
    function sample(k)
        t = (k-0.5)/n
        ϕ = 2π*t
        λ = radius*cispi(2t)
        r = iszero(θ) ? t : sin(ϕ*θ)/sinpi(2θ)
        P = cos(ϕ*θ).*_eye(f) .- r.*C
        a = exp(λ^2/2+x*λ+m*(log(radius)+im*ϕ))
        return _mul((a,o,o,inv(a)),_mul(frames[1+floor(Int,4t)],P))
    end
    values = sample.(1:n)
    Z = map(-degree:degree-1) do j
        R = (o,o,o,o)
        for k in 1:n
            R = R .+ values[k].*cispi(-2j*(k-0.5)/n)
        end
        R ./ n
    end
    function block(j)
        a,b,c,d = Z[j+degree+1]
        return [a c; b d]
    end
    # Row systems transposed, with the same block Toeplitz matrix.
    A = reduce(vcat,(reduce(hcat,(block(j-k) for j in 1:degree)) for k in 1:degree))
    rhs = reduce(vcat,(-block(-k) for k in 1:degree))
    H = A \ rhs
    U,V = -2radius*H[2,1],2radius*H[1,2]
    q = 4radius^2*H[4,1]/U-2x+2radius*H[2,2]
    return (q,q^2+2x*q+4m-2U*V)
end

"""
    inverse_monodromy(e::Equation{4}, z, data::NamedTuple; bits=256, indices, ...)

Use the full Stokes datum of PIV to initialize a local inverse from
a circle in the spectral plane. The returned radius follows from
the direct spectral map, independently of this initialization.
Requires a regular coordinate pair. See circle.md.
"""
function inverse_monodromy(e::Equation{4},z,data::NamedTuple;bits=256,
        indices=_indices(e),circle_radius=3.5,circle_degree=36,kwargs...)
    seed = _piv_circle_seed(e,z,data;radius=circle_radius,degree=circle_degree)
    target = monodromy_coordinates(e,data;indices)
    return inverse_monodromy(e,z,target;seed,bits,indices,kwargs...)
end
