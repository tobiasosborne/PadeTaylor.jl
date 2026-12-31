# Leading coefficients of elementary operations on ball series. We can
# reject an undecided domain, never choose one branch for a split input.
@inline monotone(f, x::Ball) = Ball(directed(f, x.lo, false), directed(f, x.hi, true))
Base.exp(x::Ball) = monotone(exp, x)
Base.sinh(x::Ball) = monotone(sinh, x)
Base.cosh(x::Ball) = monotone(cosh, abs(x))
Base.atan(x::Ball) = monotone(atan, x)
function Base.log(x::Ball)
    x.lo > 0 || throw(DomainError(x, "log requires a positive ball"))
    return monotone(log, x)
end
function Base.sqrt(x::Ball)
    x.lo >= 0 || throw(DomainError(x, "sqrt requires a nonnegative ball"))
    return monotone(sqrt, x)
end
function Base.asin(x::Ball)
    -1 <= x.lo && x.hi <= 1 || throw(DomainError(x, "asin requires a ball in [-1, 1]"))
    return monotone(asin, x)
end
# sin and cos are 1-Lipschitz on the real axis. No approximate reduction
# modulo 2π or test for critical points is needed, even for huge arguments.
function trigball(f, x::Ball{T}) where {T}
    m, r = midpoint(x), ballradius(x)
    r >= 2 && return Ball(-one(T), one(T))
    b = inflate(monotone(f, Ball(m)), r)
    return Ball(max(-one(T), b.lo), min(one(T), b.hi))
end
Base.sin(x::Ball) = trigball(sin, x)
Base.cos(x::Ball) = trigball(cos, x)
Base.sincos(x::Enclosure) = (sin(x), cos(x))
Base.tan(x::Enclosure) = sin(x) / cos(x)
Base.tanh(x::Enclosure) = sinh(x) / cosh(x)

function Base.exp(z::ComplexBall)
    x, y = reim(z)
    return exp(x) * complex(cos(y), sin(y))
end
function Base.log(z::ComplexBall{T}) where {T}
    x, y = reim(z)
    θ = if x.lo > 0
        atan(y / x)
    elseif y.lo > 0
        Ball{T}(π) / 2 - atan(x / y)
    elseif y.hi < 0
        -Ball{T}(π) / 2 - atan(x / y)
    else
        throw(DomainError(z, "ball meets the logarithm branch cut"))
    end
    return complex(log(abs2(z)) / 2, θ)
end
Base.sqrt(z::ComplexBall) = iszero(z) ? z : exp(log(z) / 2)
Base.sin(z::ComplexBall) = complex(sin(real(z)) * cosh(imag(z)), cos(real(z)) * sinh(imag(z)))
Base.cos(z::ComplexBall) = complex(cos(real(z)) * cosh(imag(z)), -sin(real(z)) * sinh(imag(z)))
Base.sinh(z::ComplexBall) = complex(sinh(real(z)) * cos(imag(z)), cosh(real(z)) * sin(imag(z)))
Base.cosh(z::ComplexBall) = complex(cosh(real(z)) * cos(imag(z)), sinh(real(z)) * sin(imag(z)))
Base.atan(z::ComplexBall) = (log(1 + im * z) - log(1 - im * z)) / (2im)
Base.asin(z::ComplexBall) = -im * log(im * z + sqrt(1 - z^2))
Base.:^(x::Ball, r::Rational) = isinteger(r) ? x^numerator(r) : exp(log(x) * r)
Base.:^(x::Ball, r::AbstractFloat) = isinteger(r) ? x^BigInt(r) : exp(log(x) * r)
Base.:^(x::Ball, r::Ball) = exp(log(x) * r)
Base.:^(x::ComplexBall, r::Rational) = isinteger(r) ? x^numerator(r) : exp(log(x) * r)
Base.:^(x::ComplexBall, r::AbstractFloat) = isinteger(r) ? x^BigInt(r) : exp(log(x) * r)
Base.:^(x::ComplexBall{T}, r::Ball{T}) where {T} = exp(log(x) * r)
Base.:^(x::ComplexBall{T}, r::ComplexBall{T}) where {T} = exp(log(x) * r)
