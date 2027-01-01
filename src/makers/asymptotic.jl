# Charts from a formal series at infinity (DESIGN.md §3 and §4).
#
# Let u ~ c z^α on a ray, with exponents in units of 1/q, and s = z^(-1/q). Substituted into
# u″ = f(z, u, u′) it gives a formal series u = c z^α Σ d_k y^k, d_0 = 1, in a power y of s. Neighbouring
# solutions differ from it by exp(±it), where t′² = -∂f/∂u at the leading term, so t = C z^β. On the ray t is real.

# Σ c[j+1] s^(v + b j), known through as many terms as c has.
struct Formal{T}
    v::Int
    b::Int
    c::Vector{T}
end
function _align(x::Formal{T}, y::Formal{T}) where {T}
    v = min(x.v, y.v)
    all(w -> iszero(mod(w.v - v, x.b)), (x, y)) || throw(ArgumentError("The exponents of the series are not commensurate."))
    at(w, j) = (k = j - (w.v - v) ÷ w.b; k >= 1 ? w.c[k] : zero(T))
    return v, at
end
function Base.:+(x::Formal{T}, y::Formal{T}) where {T}
    all(iszero, y.c) && return x
    all(iszero, x.c) && return y
    v, at = _align(x, y)
    return Formal(v, x.b, T[at(x, j) + at(y, j) for j in eachindex(x.c)])
end
Base.:-(x::Formal) = Formal(x.v, x.b, -x.c)
Base.:-(x::Formal, y::Formal) = x + (-y)
function Base.:*(x::Formal{T}, y::Formal{T}) where {T}
    c = zeros(T, length(x.c))
    m, n = something(findlast(!iszero, x.c), 0), something(findlast(!iszero, y.c), 0)
    for k in 1:min(length(c), m + n - 1)
        i, j = max(1, k + 1 - n), min(k, m)
        i <= j && (c[k] = conv(x.c, i, y.c, k + 1 - i, j - i + 1))
    end
    return Formal(x.v + y.v, x.b, c)
end
function Base.inv(x::Formal{T}) where {T}
    k = findfirst(!iszero, x.c)
    isnothing(k) && throw(DivideError())
    a = [x.c[k:end]; zeros(T, k - 1)]
    c = zeros(T, length(a))
    h = c[1] = inv(a[1])
    for j in 2:length(a)
        c[j] = -h * conv(a, 2, c, j - 1, j - 1)
    end
    return Formal(-(x.v + x.b * (k - 1)), x.b, c)
end
_constant(x::Formal{T}, a) where {T} = Formal(0, x.b, [j == 1 ? T(a) : zero(T) for j in eachindex(x.c)])
Base.:/(x::Formal, y::Formal) = x * inv(y)
Base.:*(a::Number, x::Formal{T}) where {T} = Formal(x.v, x.b, T(a) * x.c)
Base.:*(x::Formal, a::Number) = a * x
Base.:/(x::Formal{T}, a::Number) where {T} = Formal(x.v, x.b, x.c / T(a))
Base.:/(a::Number, x::Formal) = a * inv(x)
for f in (:+, :-)
    @eval Base.$f(x::Formal, a::Number) = $f(x, _constant(x, a))
    @eval Base.$f(a::Number, x::Formal) = $f(_constant(x, a), x)
end
Base.:+(x::Formal) = x
Base.zero(x::Formal) = _constant(x, 0)
Base.one(x::Formal) = _constant(x, 1)
Base.:^(x::Formal, n::Integer) = n < 0 ? inv(x)^(-n) : Base.power_by_squaring(x, n)
# d/dz of s^m is -(m/q) s^(m+q)
_ddz(x::Formal{T}, q) where {T} = Formal(x.v + q, x.b, T[-c * (x.v + x.b * (j - 1)) / q for (j, c) in enumerate(x.c)])

# The same series with one more coefficient at a time. A right-hand side called with these leaves a tape of its operations, and the n-th
# coefficient of each costs n products, so N coefficients of a solution cost N² of them and not N³.
struct OnlineSeries{T}
    v::Int
    b::Int
    c::Vector{T}
    rule::Any # n -> c[n], from the coefficients up to the n-th of earlier ones
    tape::Vector{Any}
end
function _online(rule, x::OnlineSeries{T}, v) where {T}
    y = OnlineSeries{T}(v, x.b, T[], rule, x.tape)
    push!(x.tape, y)
    _advance!(y, 1)
    return y
end
_advance!(y::OnlineSeries{T}, n) where {T} = (length(y.c) < n && push!(y.c, zero(T)); isnothing(y.rule) || (y.c[n] = y.rule(n)); nothing)
_coefficient(x::OnlineSeries{T}, n) where {T} = n >= 1 ? x.c[n] : zero(T)
function _sum_online(x, y, σ)
    v = min(x.v, y.v)
    all(w -> iszero(mod(w.v - v, x.b)), (x, y)) || throw(ArgumentError("The exponents of the series are not commensurate."))
    i, j = (x.v - v) ÷ x.b, (y.v - v) ÷ x.b
    return _online(n -> _coefficient(x, n - i) + σ * _coefficient(y, n - j), x, v)
end
Base.:+(x::OnlineSeries, y::OnlineSeries) = _sum_online(x, y, 1)
Base.:-(x::OnlineSeries, y::OnlineSeries) = _sum_online(x, y, -1)
Base.:-(x::OnlineSeries) = -1 * x
Base.:+(x::OnlineSeries) = x
Base.:*(x::OnlineSeries, y::OnlineSeries) = _online(x === y ? n -> sqrcoeff(x.c, n - 1) : n -> conv(x.c, 1, y.c, n, n), x, x.v + y.v)
function Base.inv(x::OnlineSeries)
    iszero(x.c[1]) && throw(DivideError()) # the leading terms cancel, see `_formal_solution`
    h = inv(x.c[1])
    c = [h]
    return _online(n -> (n == 1 && return h; resize!(c, n); c[n] = -h * conv(x.c, 2, c, n - 1, n - 1)), x, -x.v)
end
Base.:/(x::OnlineSeries, y::OnlineSeries) = x * inv(y)
Base.:*(a::Number, x::OnlineSeries{T}) where {T} = (k = T(a); _online(n -> k * x.c[n], x, x.v))
Base.:*(x::OnlineSeries, a::Number) = a * x
Base.:/(x::OnlineSeries{T}, a::Number) where {T} = inv(T(a)) * x
Base.:/(a::Number, x::OnlineSeries) = a * inv(x)
_constant(x::OnlineSeries{T}, a) where {T} = (k = T(a); _online(n -> n == 1 ? k : zero(T), x, 0))
for f in (:+, :-)
    @eval Base.$f(x::OnlineSeries, a::Number) = iszero(a) ? x : $f(x, _constant(x, a))
    @eval Base.$f(a::Number, x::OnlineSeries) = iszero(a) ? $f(x) : $f(_constant(x, a), x)
end
Base.zero(x::OnlineSeries) = _constant(x, 0)
Base.one(x::OnlineSeries) = _constant(x, 1)
Base.:^(x::OnlineSeries, n::Integer) = n < 0 ? inv(x)^(-n) : iszero(n) ? one(x) : Base.power_by_squaring(x, n)
_ddz(x::OnlineSeries, q) = _online(n -> -x.c[n] * (x.v + x.b * (n - 1)) / q, x, x.v + q)

# The N coefficients of the formal solution x z^(a/q) (1 + …) in powers of z^(-b/q). A change of u changes the residual by g s^v times it at the leading order.
function _formal_solution(f, x::T, a, q, b, N, v, g) where {T}
    try
        tape = Any[]
        u = OnlineSeries{T}(-a, b, [x], nothing, tape)
        z = OnlineSeries{T}(-q, b, [one(T)], nothing, tape)
        p = _ddz(u, q)
        r = f(z, u, p) - _ddz(p, q)
        o = (u.v + v - r.v) ÷ b
        o >= 0 && iszero(mod(u.v + v - r.v, b)) || throw(DivideError())
        for n in 2:N
            # The coefficient n - 1 is right now, and those from n on are zero so far.
            for j in (n - 1):(n + o)
                foreach(y -> length(y.c) < j && push!(y.c, zero(T)), (u, z))
                foreach(y -> _advance!(y, j), tape)
            end
            u.c[n] = -r.c[n + o] / g
        end
        return u.c[1:N]
    catch e
        e isa DivideError || rethrow()
    end
    # Leading terms that cancel in a denominator are only seen in whole series. Each step makes one more coefficient right, so the
    # n-th needs n of them.
    u = Formal(-a, b, [x, zero(T)])
    for n in 1:(N + 1)
        k = min(N, n + 2)
        u = Formal(u.v, b, [u.c[1:min(k, end)]; zeros(T, k - min(k, length(u.c)))])
        z = Formal(-q, b, [j == 1 ? one(T) : zero(T) for j in 1:k])
        p = _ddz(u, q)
        r = f(z, u, p) - _ddz(p, q)
        u = u - Formal(r.v - v, b, r.c / g)
    end
    return u.c
end

"""
    Asymptotic(eq, c, α; direction=1, digits=80, amplitude=nothing)

The maker of charts from the formal series of the solution of `u″ = f(z, u, u′)` with `u ~ c z^α` along the ray
`direction`, where `α` is rational. It computes the series from the equation: `c` only has to be near enough for
Newton's method. The condition determines a solution if the solutions near it oscillate along the ray, as
`exp(±it)` with real `t = C z^β`. Then the series holds for `|arg t| < π`, and otherwise the maker throws an
`ArgumentError`.

    m = Asymptotic(ODE((z, u, p) -> 6u^2 - z; order=2), -1/sqrt(6), 1//2)   # the tritronquée solution of P I
    A = Atlas(m)
    cover!(A, Box(-20, 20, -20, 20))

With an `amplitude` the condition is one on a family of solutions: along `direction` they differ from the
series, and from each other, by `exp(-t)` with `t > 0`. The series then holds for `|arg t| < π/2`, and the `amplitude` bounds `a` in the
difference `a exp(-t) / √|dt/dz|`, which is its form for every equation. It gives charts of that sector out to infinity, but no germ that would tell the solutions
apart, so an atlas needs those from elsewhere. `c = 0` stands for solutions that themselves decay like `a exp(-t) / √|dt/dz|`. An
example is the Hastings–McLeod solution of `q″ = xq + 2q³` with its two sectors.

    Asymptotic(eq, -im/sqrt(2), 1//2; direction=-1, amplitude=1/2) # q ~ √(-x/2) as x → -∞
    Asymptotic(eq, 0, 0; amplitude=0.3)                            # q ~ Ai(x) as x → +∞

`digits` limits the tolerance that the series can reach. The error of the sum of `n` terms is stated as
twice `√(πp/2)` times the first omitted term `|a| / |t|^p`, the factor of Olver's bounds on a Stokes line. For
`|arg t| > π/2` the distance `|Im t|` to the negative axis takes the place of `|t|` in the power. Like the error of
any chart this is an estimate.
"""
struct Asymptotic{P} <: Maker
    problem::P
    q::Int
    a::Int                            # α = a/q
    b::Int                            # y = z^(-b/q)
    direction::Complex{BigFloat}
    coefficients::Vector{Complex{BigFloat}} # c d_k
    C::Float64                        # |t| = C |z|^β
    β::Rational{Int}
    logs::Vector{Float64}             # the relative error after y^n is exp(logs[n+1] - powers[n+1] log r)
    powers::Vector{Float64}
    amplitude::Float64                # of exp(-t) for a family of solutions, or -1 for a single one
end
_limit(m::Asymptotic) = m.amplitude < 0 ? Float64(π) : π / 2 # of |arg t|
Base.show(io::IO, m::Asymptotic) = print(io, "Asymptotic(u ~ (", ComplexF64(m.coefficients[1]), ") z^(", m.a // m.q, "), ",
    length(m.coefficients), " terms)")
_formula(r::Traced) = r.f
_formula(r) = r
function Asymptotic(eq::ODE{2}, c::Number, α::Union{Integer,Rational}; direction::Number=1, digits::Integer=80, amplitude=nothing)
    a, q = numerator(α), denominator(α)
    f = _formula(eq.rhs)
    family = !isnothing(amplitude)
    iszero(c) && !family && throw(ArgumentError("Solutions that decay form a family. Give the amplitude of exp(-t)."))
    setprecision(BigFloat, ceil(Int, 4 * digits * log2(10)) + 64) do
        T = Complex{BigFloat}
        ω = T(direction)
        ω /= abs(ω)
        tiny = eps(BigFloat)^(1 // 2)
        monomial(x, v, b, N) = Formal(v, b, [j == 1 ? T(x) : zero(T) for j in 1:N])
        residual(u, z) = (p = _ddz(u, q); f(z, u, p) - _ddz(p, q))
        # The derivative ∂f/∂u at the leading term, and the step of the exponents
        N₀ = 64
        z₀ = monomial(1, -q, 1, N₀)
        x, η = T(c), eps(BigFloat)^(1 // 3)
        function slope(x)
            if iszero(x) # no size to measure the step by
                h = monomial(η, 0, 1, N₀)
                g = (f(z₀, h, 0h) - f(z₀, -h, 0h)) / 2η
                k = findfirst(y -> abs(y) > η, g.c) # past the error of the difference quotient
                isnothing(k) && throw(ArgumentError("The equation does not depend on u at the leading order."))
                return g.v + k - 1, g.c[k]
            end
            g = (f(z₀, monomial(x * (1 + η), -a, 1, N₀), monomial(0, 0, 1, N₀)) -
                 f(z₀, monomial(x * (1 - η), -a, 1, N₀), monomial(0, 0, 1, N₀))) / (2η * x)
            k = findfirst(y -> abs(y) > tiny, g.c)
            isnothing(k) && throw(ArgumentError("The equation does not depend on u at the leading order."))
            return g.v + k - 1 + a, g.c[k] # the coefficient of u, whose own power is -a
        end
        local v, g, r
        for _ in 1:60
            v, g = slope(x)
            if iszero(c)
                r = residual(monomial(0, 0, 1, N₀), z₀)
                all(iszero, r.c) || throw(ArgumentError("u = 0 does not solve the equation."))
                break
            end
            r = residual(monomial(x, -a, 1, N₀), z₀)
            r.v >= v - a || throw(ArgumentError("The terms of highest order do not balance for u ~ c z^($α)."))
            δ = r.v == v - a ? r.c[1] / g : zero(T)
            x -= δ
            abs(δ) <= 16eps(BigFloat) * abs(x) && break
            abs(δ) < abs(x) || throw(ArgumentError("The leading coefficient does not solve the equation."))
        end
        iszero(c) || abs(x - c) < abs(T(c)) / 10 || throw(ArgumentError("The leading coefficient near $c is $(ComplexF64(x))."))
        steps = [r.v + k - 1 - (v - a) for k in eachindex(r.c) if r.v + k - 1 > v - a && abs(r.c[k]) > tiny]
        b = isempty(steps) ? 1 : gcd(steps)
        β = -v // (2q) + 1
        β > 0 || throw(ArgumentError("Infinity is not an irregular singularity here."))
        w = -g * ω^(-v // q) * ω^2 # (dt/d|z|)² along the ray
        # The ray itself, if the direction was given in fewer digits
        θ = angle(family ? -w : w)
        abs(θ) < 1e-12 && (ω *= cis(-θ / (2β)); w = -g * ω^(-v // q) * ω^2)
        abs(imag(w)) <= sqrt(tiny) * abs(w) && (family ? real(w) < 0 : real(w) > 0) || throw(ArgumentError(family ?
            "Neighbouring solutions do not differ by a real exponential along this ray." :
            "Neighbouring solutions do not oscillate along this ray, so the condition does not single one out."))
        C = Float64(sqrt(abs(g)) / β)
        iszero(c) && return Asymptotic(eq, q, a, 1, ω, [x], C, β, [-Inf], [1.0], Float64(amplitude))
        # The smallest term is exp(-|t|) at |t| = p.
        N = ceil(Int, 1.3 * digits * log(10) * Float64(β) * q / b) + 2
        # The difference quotients above lose digits, and the recursion does not.
        cs = setprecision(() -> _formal_solution(f, x, a, q, b, N, v, g), BigFloat, ceil(Int, 2 * digits * log2(10)) + 64)
        powers = [(n + 1) * b / (q * Float64(β)) for n in 0:(N - 2)]
        logs = map(0:(N - 2)) do n
            p, y = powers[n + 1], abs(cs[n + 2] / cs[1])
            iszero(y) ? -Inf : log(2sqrt(π * (p / 2 + 0.32))) + Float64(log(y)) + p * log(C)
        end
        return Asymptotic(eq, q, a, b, ω, cs, C, β, logs, powers, family ? Float64(amplitude) : -1.0)
    end
end

# t and its derivative, and the distance r that stands for |t| in the errors: that from the negative axis if |arg t| > π/2,
# and for a family that from the imaginary axis, where the exponentials stop to decay.
function _boutroux(m::Asymptotic, z)
    x = ComplexF64(z)
    w = x / ComplexF64(m.direction)
    β = Float64(m.β)
    T, θ = m.C * abs(w)^β, β * angle(w)
    r = m.amplitude >= 0 ? (abs(θ) < π / 2 ? T * cos(θ) : 0.0) :
        abs(θ) <= π / 2 ? T : abs(θ) < π ? T * sin(abs(θ)) : 0.0
    t = T * cis(θ)
    return (; t, dt=β * t / x, θ, r)
end
_leading(m::Asymptotic, z) = Float64(abs(m.coefficients[1])) * abs(ComplexF64(z))^(m.a / m.q)
# The number n of corrections with the least error at the distance r, and the distance from which a
# relative error can be reached.
# The errors of a solution that decays are absolute, those of a series relative to its leading term.
_unit(m::Asymptotic, z) = iszero(m.coefficients[1]) ? 1.0 : _leading(m, z)
# The factor of exp(-t) in units of these
_exponential(m::Asymptotic, z) = m.amplitude > 0 ? m.amplitude / (sqrt(abs(_boutroux(m, z).dt)) * _unit(m, z)) : 0.0
_truncation(m::Asymptotic, r) = argmin(n -> m.logs[n + 1] - m.powers[n + 1] * log(r), 0:(length(m.logs) - 1))
_omitted(m::Asymptotic, n, r, factor=0.0) = r > 0 ? exp(m.logs[n + 1] - m.powers[n + 1] * log(r)) + factor * exp(-r) : Inf
function _reach(m::Asymptotic, error, factor=0.0)
    error > 0 || return Inf
    factor > 0 || return minimum(exp((l - log(error)) / p) for (l, p) in zip(m.logs, m.powers))
    iszero(m.coefficients[1]) && return max(log(factor / error), 1.0)
    # Half of the error for the series and half for the exponential
    return max(minimum(exp((l - log(error / 2)) / p) for (l, p) in zip(m.logs, m.powers)), log(2factor / error))
end
# How far, in units of t, a point is inside the region where the sum meets a tolerance. The sum is read on the
# sphere at the scale s, and a germ needs the state.
const SERIES_ROUNDINGS = 8
function _read_margin(m, z, tol, s, u)
    size, unit = _leading(m, z), _unit(m, z)
    unit > 0 || return -Inf
    return _boutroux(m, z).r - _reach(m, tol * (1 + (size / s)^2) / unit - SERIES_ROUNDINGS * u, _exponential(m, z))
end
function _germ_margin(m, z, tol, u)
    size, b = _unit(m, z), _boutroux(m, z)
    size > 0 || return -Inf
    return b.r - _reach(m, tol / (size * max(1, 2abs(b.dt))) - SERIES_ROUNDINGS * u, _exponential(m, z))
end

"""The sum of a formal series at infinity after `n` corrections, see [`Asymptotic`](@ref)."""
struct AsymptoticSum{T,W,M<:Asymptotic} <: Approximant
    maker::M
    coefficients::Vector{Complex{T}}
    wide::Vector{Complex{W}} # all of them, for germs
    order::Int
end
function AsymptoticSum(m::Asymptotic, ::Type{T}, n) where {T}
    W = typeof(_widen(zero(T)))
    return AsymptoticSum{T,W,typeof(m)}(m, Complex{T}.(m.coefficients[1:(n + 1)]), Complex{W}.(m.coefficients), n)
end
singularities(::AsymptoticSum) = ()
# The root of z in the sector about the direction, by Newton's method in a wide type.
function _sector_root(m, z::Complex{T}) where {T}
    m.q == 1 && return z
    ω = Complex{T}(m.direction)
    w = z / ω
    x₀ = ComplexF64(w)^(1 / m.q)
    x = Complex{T}(x₀)
    for _ in 1:(T === Float64 ? 1 : 2 + ceil(Int, log2(precision(T) / 53)))
        x -= (x^m.q - w) / (m.q * x^(m.q - 1))
    end
    return isone(ω) ? x : x * Complex{T}(m.direction^(1 // m.q))
end
function _sum(m, c, n, z::Complex{T}, ::Val{D}) where {T,D}
    x = _sector_root(m, z)
    y = inv(x)^m.b
    lead = m.a >= 0 ? x^m.a : inv(x)^(-m.a)
    return ntuple(Val(D)) do d
        v = zero(z)
        for k in n:-1:0
            f = c[k + 1]
            for i in 0:(d - 2) # the falling factorial of the exponent
                f *= T(m.a - k * m.b - i * m.q) / m.q
            end
            v = muladd(v, y, f)
        end
        lead * v / z^(d - 1)
    end
end
derivatives(a::AsymptoticSum{T}, z, d::Val) where {T} = _sum(a.maker, a.coefficients, a.order, Complex{T}(z), d)
(a::AsymptoticSum)(z) = first(derivatives(a, z, Val(1)))

struct AsymptoticError{A,C,S}
    approximant::A
    coordinate::C
    scale::S
end
value_scale(p::AsymptoticError) = p.scale
function _absolute(p::AsymptoticError, t)
    S, a = typeof(p.scale), p.approximant
    iszero(t) && p.coordinate isa Composed && return S(Inf) # infinity itself
    z = from_local(p.coordinate, t)
    # The precision of the chart, whatever that of BigFloat is now
    e = _omitted(a.maker, a.order, _boutroux(a.maker, z).r, _exponential(a.maker, z)) + SERIES_ROUNDINGS * exp2(1.0 - precision(p.scale))
    return S(_unit(a.maker, z) * e)
end
absolute_error(p::AsymptoticError, t) = _absolute(p, t)
function (p::AsymptoticError)(t)
    iszero(t) && p.coordinate isa Composed && return zero(p.scale)
    return _absolute(p, t) / (1 + abs2(_leading(p.approximant.maker, from_local(p.coordinate, t)) / p.scale))
end

# The largest disc about c on whose rim a margin is not negative. It must not meet the rays arg t = ±π, or ±π/2 for a family. The region
# leaves out a strip about each of them, which can be narrow against the disc, so the rim is
# tested where it comes nearest to them and to the origin as well.
function _margin_radius(m, margin, c)
    margin(c) > 0 || return 0.0
    near = [-c / abs(c)]
    hi = 0.98abs(c)
    for s in (1, -1)
        w = c / (ComplexF64(m.direction) * cis(s * min(π, _limit(m) / Float64(m.β))))
        real(w) > 0 || continue
        hi = min(hi, abs(imag(w)))
        push!(near, -im * sign(imag(w)) * c / w * abs(w) / abs(c))
    end
    rim = [near; [cispi(k / 24) for k in 0:47]]
    ok(R) = all(v -> margin(c + R * v) >= 0, rim)
    lo = 0.0
    ok(hi) && return hi
    while hi - lo > 0.01hi && hi > 1e-6abs(c)
        R = (lo + hi) / 2
        ok(R) ? (lo = R) : (hi = R)
    end
    return lo
end

"""
    makechart(m::Asymptotic, eq, w; tol, germ_tol, value_scale=1, T=Float64, margin=0)

A chart on a large disc that contains `w` well inside, from the formal series. Throws a [`KernelFailure`](@ref)
if the series does not meet `tol` at `w` with `margin` to spare, in units of the exponent `t`.
"""
function makechart(m::Asymptotic, eq::ODE{2}, w::Number; tol=1e-10, germ_tol=tol/100, value_scale=1, T=Float64, margin=0)
    x, s, u = ComplexF64(w), Float64(value_scale), Float64(eps(T))
    reads(z) = _read_margin(m, z, Float64(tol), s, u)
    reads(x) > margin || throw(KernelFailure("The asymptotic series does not meet the tolerance at $x."))
    # Move the centre away from the edge of the region as long as the disc gets larger.
    b = _boutroux(m, x)
    n = m.amplitude >= 0 ? conj(b.dt) : abs(b.θ) <= π / 2 ? b.t * conj(b.dt) : sign(b.θ) * im * conj(b.dt)
    n /= abs(n)
    c, R = x, _margin_radius(m, reads, x)
    ρ = 1 / abs(b.dt)
    while ρ < 2abs(x)
        y = x + ρ * n
        r = _margin_radius(m, reads, y)
        ρ <= 0.95r && r > R && ((c, R) = (y, r))
        ρ *= 1.5
    end
    R > 0 || throw(KernelFailure("The asymptotic series does not meet the tolerance about $x."))
    wide = Float64(eps(typeof(_widen(zero(T)))))
    h = min(R, _margin_radius(m, z -> _germ_margin(m, z, Float64(germ_tol), wide), c))
    centre, radius = Complex{T}(c), T(R)
    order = _truncation(m, minimum(k -> _boutroux(m, c + R * cispi(k / 24)).r, 0:47))
    φ = Affine(centre, radius)
    a = AsymptoticSum(m, T, order)
    p = ErrorProfile(AsymptoticError(a, φ, T(value_scale)); tol=T(tol), germ_tol=T(germ_tol))
    return Chart(φ, a; domain=Disc(centre, radius), germ_domain=h > 0 ? Disc(centre, T(h)) : nothing,
                 profile=p, provenance=(; maker=m, parent=0))
end
const SeriesChart = Chart{<:Coordinate,<:AsymptoticSum}
# In the root x of z the sum is a Laurent polynomial. All roots of u - value, of which those outside the chart mean nothing.
function _charted_zeros(c::SeriesChart, value)
    a = c.approximant
    m = a.maker
    T = typeof(real(a.coefficients[1]))
    low = min(0, m.a - m.b * a.order)
    p = zeros(Complex{T}, max(m.a, 0) - low + 1)
    foreach(k -> p[m.a - m.b * k - low + 1] += a.coefficients[k + 1], 0:a.order)
    p[1 - low] -= Complex{T}(value)
    d = something(findfirst(!iszero, p), 1)
    out = Feature{T}[]
    for x in _simple_roots(p[d:end], length(p) - d)
        z = x^m.q
        isfinite(z) && z in c && abs(_sector_root(m, z) - x) <= abs(x) / 1000 || continue
        for _ in 1:3
            u, du = derivatives(c, z, Val(2))
            z -= (u - Complex{T}(value)) / du
        end
        z in c || continue
        du = derivatives(c, z, Val(2))[2]
        e = error_at(c, z) / abs(du) + eps(T) * abs(z)
        any(f -> abs(f.location - z) <= 10e, out) || push!(out, Feature{T}(z, 1, du, zero(z), e, false, false, false, false, true))
    end
    return out
end
state(::ODE{D}, c::SeriesChart, z) where {D} = derivatives(c, z, Val(D))
germ_at(eq, c::SeriesChart, z; sheet=c.sheet) = _series_germ(c.approximant, z, sheet)
function _series_germ(a::AsymptoticSum{T,W}, z, sheet=1) where {T,W}
    m, x = a.maker, Complex{T}(z)
    b = _boutroux(m, x)
    n, δ = _truncation(m, b.r), _exponential(m, x)
    # Far out a few terms are enough, and the coefficients of the last ones are too large for W.
    n = something(findfirst(k -> isfinite(m.powers[k + 1]) && _omitted(m, k, b.r) <= Float64(eps(W)) / 4, 0:n), n + 1) - 1
    e = T(_unit(m, x) * (_omitted(m, n, b.r, δ) + SERIES_ROUNDINGS * Float64(eps(W))))
    # The error is about exp(±it)/t^p.
    return Germ(x, _sum(m, a.wide, n, Complex{W}(x), Val(2)), (e, e * T(abs(b.dt) * (1 + m.powers[n + 1] / b.r))), sheet)
end

# One chart for the whole region where the series holds, out to infinity.
struct SeriesRegion{M<:Asymptotic}
    maker::M
    tol::Float64
    scale::Float64
    unit::Float64
end
Base.in(z::Number, d::SeriesRegion) = isfinite(z) && !iszero(z) && _read_margin(d.maker, z, d.tol, d.scale, d.unit) >= 0
function _infinity_chart(m, ::Type{T}, tol, s, ρ) where {T}
    φ = Affine(zero(Complex{T}), inv(T(ρ))) ∘ Inversion()
    a = AsymptoticSum(m, T, _truncation(m, _boutroux(m, ρ * ComplexF64(m.direction)).r))
    return Chart(φ, a; domain=SeriesRegion(m, Float64(tol), Float64(s), Float64(eps(T))), germ_domain=nothing,
                 profile=ErrorProfile(AsymptoticError(a, φ, T(s)); tol=T(tol), germ_tol=T(tol)), provenance=(; maker=m, parent=0))
end
const InfinityChart = Chart{<:Composed,<:AsymptoticSum}
# Points of a disc at which the chart at infinity can be compared with it, the deepest in its region first.
function _witness(a::Chart{<:Affine}, b::InfinityChart)
    a.domain isa Disc || return nothing
    d = b.domain
    c, R = center(a), a.domain.radius
    z = argmax(z -> _read_margin(d.maker, z, d.tol, d.scale, d.unit), [c; [c + 0.9R * oftype(c, cispi(k / 4)) for k in 0:7]])
    return z in a && z in b ? z : nothing
end
_witness(a::InfinityChart, b::Chart{<:Affine}) = _witness(b, a)

"""
    Dispatch(continuation, sources...)

Several makers for one atlas (DESIGN.md §3). [`cover!`](@ref) asks the series first, at a point that lies inside the
region where the series meets the read tolerance, by [`HANDOVER`](@ref PadeTaylor.HANDOVER) units of `t`. Elsewhere it continues
the solution from germs, and where that is refused it asks the series once more. A source may also be a [`Known`](@ref) solution.
"""
struct Dispatch{C<:Maker,M<:Tuple{Vararg{Maker}}} <: Maker
    continuation::C
    sources::M # one series for each sector, or a `Known` solution
end
Dispatch(c::Maker, ms::Maker...) = Dispatch(c, ms)
"""The series is asked first where its error is `exp(-HANDOVER)` of the read tolerance."""
const HANDOVER = 0.25
const KNOWN_BUDGET = 50
_continuation(m::Dispatch) = m.continuation
_series_chart(m, A, w, margin) = nothing
function _series_chart(m::Dispatch, A, w, margin)
    for a in m.sources
        try
            c = _source_chart(a, m.continuation, A, w, margin)
            isnothing(c) || return c
        catch e
            e isa KernelFailure || rethrow()
        end
    end
    return nothing
end
_source_chart(a::Asymptotic, continuation, A, w, margin) =
    makechart(a, A.problem, w; tol=A.tol * A.scale, germ_tol=A.germ_tol * A.scale, value_scale=A.scale, T=typeof(A.tol), margin)

"""
    Known(germ)

A maker for a solution that can be evaluated by other means, from a closed form for example: `germ(z)` returns its [`Germ`](@ref)
at a point, with its error, and throws a `KernelFailure` where it cannot. In a [`Dispatch`](@ref) with a `Continuation`, growth goes on from germs of its own as long as
their errors stay below `1/$(KNOWN_BUDGET)` of the read tolerance, and then it takes a fresh one. So an atlas of an unstable solution covers any
box, and the closed form is evaluated only as often as the instability asks for.
"""
struct Known{F} <: Maker
    germ::F
end
function _source_chart(a::Known, continuation, A, w, margin)
    gap, radius = _nearest_disc(A.index, w)
    T = typeof(A.tol)
    if margin == HANDOVER # the first time: only where the errors of the neighbours are used up
        near = touching(A.index, Disc(w, max(gap, zero(gap)) + radius / 2))
        any(k -> (c = A[A.ids[k]]; chordal_error_at(c, center(c)) <= A.tol * A.scale / KNOWN_BUDGET), near) && return nothing
    end
    best = nothing
    for r in (radius, radius / 4), x in (0, (cispi(k / 3 + 1 / 7) / 2 for k in 0:5)...), m in _degrees(continuation)
        c = try
            makechart(m, A.problem, a.germ(Complex{T}(w + r * x)); tol=A.tol * A.scale, germ_tol=A.germ_tol * A.scale, value_scale=A.scale)
        catch e
            e isa Union{KernelFailure,UnboundedTail,JetOverflow,SingularGerm} || rethrow()
            continue
        end
        w in c.domain && !_exhausted(A, c) || continue
        c.domain.radius >= radius / SHRINK && _leads_on(A, m, c) && return c
        (isnothing(best) || _useful_radius(c) > _useful_radius(best)) && (best = c)
    end
    return best
end

"""
    Atlas(m::Asymptotic; T=Float64, tol=1e-10, germ_tol, scale=1, kernel=PadeKernel(20,20))

An atlas of the solution that an asymptotic condition singles out, with no values given. The first charts are a
chain by continuation along the ray, from a germ of the series where it is good to `germ_tol` nearly to the origin. One more chart holds the region out to infinity. Extend it with [`cover!`](@ref).

Where neighbouring solutions diverge as `exp(|t|)`, continuation is good to `tol` up to about `log(tol/germ_tol)` in `|t|`, and
the series from about `log(1/tol)` on. So the default `germ_tol` is `tol²/1000`, if the arithmetic has the digits.
"""
function Atlas(m::Asymptotic; T::Type=Float64, tol=1e-10, scale=1, kernel=PadeKernel(20, 20), order=_defaultorder(kernel),
               germ_tol=nothing)
    m.amplitude < 0 || throw(ArgumentError("The condition belongs to a family of solutions. Supply a germ, and the series in a `Dispatch`."))
    W = typeof(_widen(zero(T)))
    t = T(tol)
    g = isnothing(germ_tol) ? max(t^2 / 1000, 2^8 * T(eps(W))) : T(germ_tol)
    s, ω = Float64(scale), ComplexF64(m.direction)
    at(τ) = (τ / m.C)^(1 / Float64(m.β)) * ω
    # The distances along the ray from which the series is good enough
    function from(margin)
        τ = 1.0
        while !(margin(at(τ)) >= 0)
            τ *= 1.02
            τ < 1e6 || throw(ArgumentError("The series does not reach the tolerance. Use a larger one, more digits or a wider number type."))
        end
        return τ
    end
    far = from(z -> _germ_margin(m, z, Float64(g * scale), Float64(eps(W))))
    near = from(z -> _read_margin(m, z, Float64(t * scale), s, Float64(eps(T))))
    germ = _series_germ(AsymptoticSum(m, T, 0), Complex{T}(at(far)))
    maker = Continuation(kernel; order)
    c = makechart(maker, m.problem, germ; tol=t * T(scale), germ_tol=g * T(scale), value_scale=T(scale))
    A = Atlas(m.problem, c; maker=Dispatch(maker, m), tol=t, germ_tol=g, scale=T(scale))
    # The errors of germs grow along any way that leaves the ray and comes back, since then each of exp(±it) grows
    # once. So the chain follows the ray through the core, and all other lineages start from it.
    z₀ = center(c)
    report = cover!(A, Segment(z₀, Complex{T}(at(max(near - 2, near / 2)))); maker)
    report.covered || throw(KernelFailure("Continuation from the series does not reach the edge of its region."))
    cover!(A, Segment(z₀, Complex{T}(at(min(1, near / 2)))); maker, maxcharts=1000)
    return glue!(A, _infinity_chart(m, T, t * T(scale), s, abs(at(near))))
end

export Outwards
"""
    Outwards(r₀, α, β)

The points `|z| ≥ r₀` with `α ≤ arg z ≤ β`, out to infinity, as a target of [`cover!`](@ref). The charts at infinity of the atlas hold all but a bounded part of it, and growth covers
the rest with discs. Where they begin to hold it is found on a grid of directions.
"""
struct Outwards
    r::Float64
    α::Float64
    β::Float64
    function Outwards(r, α, β)
        0 < r < Inf || throw(InvalidDomain("The sector begins at a positive radius, got $r."))
        0 < β - α < 2π || throw(InvalidDomain("A sector needs α < β < α + 2π, got α = $α, β = $β."))
        return new(r, α, β)
    end
end
Base.in(z::Number, d::Outwards) = abs(z) >= d.r && mod(Float64(angle(z)) - d.α, 2π) <= d.β - d.α
# The radius from which on the charts at infinity hold the sector
function _far_radius(A::Atlas, d::Outwards)
    far = [c.domain for c in A if c.domain isa SeriesRegion]
    isempty(far) && throw(ArgumentError("The atlas has no chart at infinity, so it covers bounded regions only."))
    holds(r, θ) = all(j -> any(e -> r * 4.0^j * cis(θ) in e, far), 0:20)
    return maximum(range(d.α, d.β; length = 65)) do θ
        r = d.r
        while !holds(r, θ)
            r *= 1.1
            r < 1e8 || throw(ArgumentError("No chart at infinity holds the direction arg z = $(round(θ; digits = 3))."))
        end
        r
    end
end
function cover!(A::Atlas, d::Outwards; kwargs...)
    R = _far_radius(A, d)
    R > d.r || return GrowthReport(true, 0, 0, :covered)
    T = typeof(A.tol)
    return cover!(A, sector(zero(Complex{T}), T(d.r), T(1.1R), T(d.α), T(d.β)); kwargs...)
end
