# The distributions of Tracy and Widom on the real line. With q of Hastings and McLeod, I(x) = ∫ₓ^∞ q and ℓ(x) = log F₂(x) = -∫ₓ^∞ (q′² - t q² - q⁴) dt,
#
#     log F₁ = (ℓ - I)/2,     log F₂ = ℓ,     log F₄ = ℓ/2 + log cosh(I/2).
#
# The table holds the logarithm with a relative error, so that F is right where it is small and 1 - F where that is small.

"""
    tracy_widom(β=2; T=Float64, region=Box(-10.0, 6.0, -2.0, 2.0), kwargs...)

The distribution function `F` of Tracy and Widom for the largest eigenvalue of a random matrix, `β = 1` (real symmetric), `2` (Hermitian) or `4`
(quaternionic self-dual), as a function of a real or complex argument.

    F = tracy_widom(2)
    F(-2.0)               # 0.41322414250512257
    F'(-2.0)              # the density
    ccdf(F, 10.0)         # 1 - F, with all its digits
    logcdf(F, -100.0)     # log F, where F is below the smallest number
    quantile(F, 0.95)
    mean(F), var(F), skewness(F), kurtosis(F)

It comes from the solution `q` of Hastings and McLeod, [`hastings_mcleod`](@ref):

    (log F₂)′ = q′² - x q² - q⁴,     (log F₁)′ = (q + (log F₂)′)/2,     F₄ = (F₁ + F₂/F₁)/2,     F(+∞) = 1.

For `β = 4` some authors scale the argument: their `F₄(x)` is `F(√2 x)` here. The kurtosis is the excess over that of a Gaussian.

For `β = 1` and `2`, `F` is an entire function: `atlas(F)` has it over `region`, as Okamoto's `τ` function of `q` (for `β = 1` of `-q`, up to the factor `exp(-x³/24)`).
`zeros(F)` are its complex zeros, `hamiltonian(F)` its logarithmic derivative, and a complex argument reads it.
"""
function tracy_widom(β::Integer = 2; T::Type = Float64, kwargs...)
    β in (1, 2, 4) || throw(ArgumentError("β is 1, 2 or 4."))
    T === Float64 || β != 4 || throw(ArgumentError("For T = $T use F₄ = (F₁ + F₂/F₁)/2."))
    return TracyWidom{T}(Int(β), _tracy_widom_line(β), _once(() -> _tracy_widom_atlas(β; T, kwargs...)))
end
struct TracyWidom{T} <: Function
    β::Int
    line::RealLine{Float64} # of log F
    build::Any
end
Base.show(io::IO, F::TracyWidom) = print(io, "tracy_widom($(F.β))")
Base.show(io::IO, ::MIME"text/plain", F::TracyWidom) = print(io, "tracy_widom($(F.β)), the distribution of Tracy and Widom for β = $(F.β)")
Base.broadcastable(F::TracyWidom) = Ref(F)
atlas(F::TracyWidom) = F.build()
Base.zeros(F::TracyWidom; kwargs...) = zeros(atlas(F); kwargs...)
hamiltonian(F::TracyWidom; kwargs...) = hamiltonian(atlas(F); kwargs...)
PadeTaylor.cover!(F::TracyWidom, args...; kwargs...) = cover!(atlas(F), args...; kwargs...)

@inline function _with_log(f, F::TracyWidom, x::Float64)
    l = F.line
    x >= _TW_RIGHT && return f(l.right, x)
    i = _piece(l, x)
    i == 0 || return f(@inbounds(l.pieces[i]), x)
    return f(x < 0 ? l.left : l.right, x)
end
"`log(F(x))` for a distribution `F`, with a relative error, and so right where `F(x)` is 0 or 1 in floating-point numbers. See [`tracy_widom`](@ref)."
@inline logcdf(F::TracyWidom, x::Real) = _with_log(_value, F, Float64(x))
"`1 - F(x)` for a distribution `F`, with a relative error. See [`tracy_widom`](@ref)."
@inline ccdf(F::TracyWidom, x::Real) = -expm1(logcdf(F, x))
(F::TracyWidom)(z::Number) = atlas(F)(z)
@inline (F::TracyWidom{Float64})(x::Real) = exp(logcdf(F, x))
struct Density{F <: TracyWidom} <: Function
    of::F
end
Base.adjoint(F::TracyWidom) = Density(F)
Base.show(io::IO, d::Density) = print(io, d.of, "'")
Base.broadcastable(d::Density) = Ref(d)
@inline (d::Density)(x::Real) = ((l, e) = _with_log(_state, d.of, Float64(x)); l == -Inf ? 0.0 : e * exp(l))
PadeTaylor.derivatives(F::TracyWidom{Float64}, x::Real, ::Val{2}) = (F(x), F'(x))
PadeTaylor.error_at(F::TracyWidom, z::Number) = PadeTaylor.error_at(atlas(F), z)
function PadeTaylor.error_at(F::TracyWidom{Float64}, x::Real)
    δ = _with_log((p, x) -> _errors(p, x)[1], F, Float64(x))
    v = F(x)
    isfinite(x) || return v * eps()
    iszero(v) && return nextfloat(0.0)
    return max(nextfloat(0.0), v * (δ + eps()))
end
value_and_error(F::TracyWidom{Float64}, x::Real) = (F(x), PadeTaylor.error_at(F, x))

"""
    quantile(F, p)
    quantile(F; upper=p)

The point where the distribution `F` of [`tracy_widom`](@ref) has the value `p`, or `1 - F` has it: with `upper`, small `p` keep their digits.
"""
function Statistics.quantile(F::TracyWidom{Float64}, p::Real = NaN; upper::Real = NaN)
    isnan(p) == isnan(upper) && throw(ArgumentError("Give p or upper."))
    q = Float64(isnan(p) ? upper : p)
    0 <= q <= 1 || throw(DomainError(q, "A probability is between 0 and 1."))
    (q == 0 || q == 1) && return (q == 0) == isnan(upper) ? -Inf : Inf
    # Newton for the logarithm of the smaller side, which is concave, between two bounds
    low = isnan(upper) ? q <= 0.5 : q > 0.5
    y = isnan(upper) ? (low ? log(q) : log1p(-q)) : (low ? log1p(-q) : log(q))
    f(x) = (l = logcdf(F, x); low ? l : log(-expm1(l)))
    a, b = -1.0, 1.0
    while (f(a) - y) * (low ? 1 : -1) > 0
        a *= 2
    end
    while (f(b) - y) * (low ? 1 : -1) < 0
        b *= 2
    end
    x = (a + b) / 2
    for _ in 1:200
        r = f(x) - y
        (r > 0) == low ? (b = x) : (a = x)
        l, e = _with_log(_state, F, x)
        next = x - r / (low ? e : e * exp(l) / expm1(l))
        a < next < b || (next = (a + b) / 2)
        abs(next - x) <= 2eps(x) + 1e-300 && return next
        x = next
    end
    return x
end
Statistics.mean(F::TracyWidom) = _tracy_widom_moments(F.β)[1]
Statistics.var(F::TracyWidom) = _tracy_widom_moments(F.β)[2]
Statistics.std(F::TracyWidom) = sqrt(var(F))
"The skewness of a distribution. See [`tracy_widom`](@ref)."
skewness(F::TracyWidom) = _tracy_widom_moments(F.β)[3]
"The kurtosis of a distribution, less the 3 of a Gaussian. See [`tracy_widom`](@ref)."
kurtosis(F::TracyWidom) = _tracy_widom_moments(F.β)[4]

# --- The table ----------------------------------------------------------------

const _TW_LEFT, _TW_AIRY, _TW_RIGHT = -16, 10, 18
# log F from ℓ, ℓ′, I and q
function _tw_log(β, l, e, i, q)
    β == 2 && return l, e
    β == 1 && return (l - i) / 2, (e + q) / 2
    t = exp(-i)
    small = i < 1 ? log1p(2sinh(i / 4)^2) : i / 2 + log1p(t) - log(oftype(i, 2))
    return l / 2 + small, e / 2 - q / 2 * tanh(i / 2)
end

# ℓ and I at -s, with their derivatives, from the series q = √(s/2) Σ aₖ s^(-3k). The constants are those of Deift, Its and Krasovsky and of Baik, Buckingham and DiFranco.
function _tw_series(::Type{T}, K = 24) where {T}
    a = T[1]
    square(c, k) = sum(j -> c[j + 1] * c[k - j + 1], 0:k)
    for k in 1:K
        d = T(1) / 2 - 3(k - 1)
        push!(a, 0)
        b = [square(a, j) for j in 0:k]
        push!(b, 0)
        rest = sum(j -> a[j + 1] * b[k - j + 1], 0:k)
        a[k + 1] = (d * (d - 1) * a[k] - rest) / 2
    end
    b = [square(a, k) for k in 0:K]
    c = [a[k + 1] * (T(1) / 2 - 3k) for k in 0:K]
    e = [b[k + 1] / 2 - square(b, k) / 4 + (k == 0 ? zero(T) : square(c, k - 1) / 2) for k in 0:K]
    χ = log(T(2)) / 24 + T(big"-0.165421143700450929213919661023672781049628217061")
    return function (s)
        y = inv(s^3)
        l, de, i, q = χ - e[2] * log(s), zero(T), log(T(2)) / 2, zero(T)
        p, least = one(T), typemax(Float64)
        for k in 0:K
            size = Float64(abs(e[k + 1] * p))
            size < least || break
            least = size
            k == 1 || (l -= e[k + 1] * p * s^3 / (3 - 3k))
            de += e[k + 1] * p * s^2
            i += a[k + 1] * p * s * sqrt(s / 2) / (T(3) / 2 - 3k)
            q += a[k + 1] * p * sqrt(s / 2)
            p *= y
        end
        return l, de, i, q
    end
end
_tw_ai(f, x::BigFloat) = BigFloat(f(Nemo.ArbField(precision(BigFloat))(x)))
# ℓ, ℓ′, I and q far to the right, where q = Ai up to a factor 1 + O(Ai²)
function _tw_airy(x)
    r = 2sqrt(x)
    l = e = i = zero(x)
    # In y = 2√x s, the Ai² integrals decay at least as exp(-y), but
    # the integral I of Ai only as exp(-y/2). At y=60 its relative
    # tail can still be 9e-14, amplified by O(x^(3/2)) in log F₄.
    for (a, b) in ((0, 4), (4, 12), (12, 28), (28, 60), (60, 120)), (t, w) in zip(_TW_GAUSS...)
        s = (a + b + (b - a) * t) / (2r)
        q, h = _tw_ai(Nemo.airy_ai, x + s), (b - a) * w / (2r)
        l -= h * s * q^2
        e += h * q^2
        i += h * q
    end
    return l, e, i, _tw_ai(Nemo.airy_ai, x)
end
# Gauss's nodes and weights on [-1, 1]
function _gauss(n, ::Type{T}) where {T}
    xs, ws = T[], T[]
    for k in 1:n
        x = T(-cospi((k - 0.25) / (n + 0.5)))
        d = zero(T)
        for _ in 1:8
            p, r = one(T), x
            for j in 2:n
                p, r = r, ((2j - 1) * x * r - (j - 1) * p) / j
            end
            d = n * (x * r - p) / (x^2 - 1)
            x -= r / d
        end
        push!(xs, x)
        push!(ws, 2 / ((1 - x^2) * d^2))
    end
    return xs, ws
end
const _TW_GAUSS = setprecision(() -> _gauss(24, BigFloat), BigFloat, 160)

# The three tables and the moments, from one pass over the line. On each panel q and ℓ′ are Chebyshev sums, which are integrated from the right.
function _tracy_widom_build()
    setprecision(BigFloat, 160) do
        hm = hastings_mcleod()
        cover!(hm, Segment(complex(float(_TW_LEFT)), complex(float(_TW_AIRY))))
        on_atlas = _states(atlas(hm), Direct())
        function state(x)
            x >= _TW_AIRY && return _tw_ai(Nemo.airy_ai, x), _tw_ai(Nemo.airy_ai_prime, x)
            for (a, b, states, _) in _better(hm)
                a <= x <= b && return big.(states(x)[1:2])
            end
            return big.(on_atlas(x)[1:2])
        end
        n, w = 26, big(1) / 2
        nodes = [cospi((2big(k) - 1) / 2n) for k in 1:n]
        chebyshev(k, t) = cos(k * acos(t))
        fit = [(j == 0 ? 1 : 2) * chebyshev(j, t) / n for j in 0:(n - 1), t in nodes]
        function integral(c) # the primitive that vanishes at t = 1
            d = zeros(BigFloat, n + 1)
            at(j) = j < n ? c[j + 1] : zero(BigFloat)
            for j in 1:n
                d[j + 1] = ((j == 1 ? 2 : 1) * at(j - 1) - at(j + 1)) / 2j
            end
            d[1] = -sum(d)
            return d
        end
        function clenshaw(c, t)
            a = b = zero(t)
            for k in length(c):-1:2
                a, b = 2t * a - b + c[k], a
            end
            return t * a - b + c[1]
        end
        count = 2 * (_TW_RIGHT - _TW_LEFT)
        panels = Vector{NTuple{4, Vector{BigFloat}}}(undef, count)
        l, _, i, _ = _tw_airy(big(float(_TW_RIGHT)))
        for k in count:-1:1
            c = _TW_LEFT + (k - big(1) / 2) * w
            s = [(x = c + w / 2 * t; (q, v) = state(x); (q, v^2 - q^2 * (x + q^2))) for t in nodes]
            cq, ce = fit * first.(s), fit * last.(s)
            dl, di = w / 2 .* integral(ce), -w / 2 .* integral(cq)
            dl[1] += l
            di[1] += i
            panels[k] = (dl, ce, di, cq)
            l, i = clenshaw(dl, big(-1)), clenshaw(di, big(-1))
        end
        function all_at(x)
            k = clamp(floor(Int, (x - _TW_LEFT) / w) + 1, 1, count)
            t = (x - _TW_LEFT - (k - big(1) / 2) * w) * 2 / w
            return map(c -> clenshaw(c, t), panels[k])
        end
        # The constants at -∞ are known, and check the integral over the whole line.
        known = _tw_series(BigFloat)(big(float(-_TW_LEFT)))
        max(abs(known[1] - l), abs(known[3] - i)) < 1e-17 || error("The integrals over q disagree with the constants at -∞: $(Float64.((known[1] - l, known[3] - i))).")
        return map((1, 2, 4)) do β
            edges, pieces = Float64[], Piece{Float64}[]
            states(x) = (v = _tw_log(β, all_at(big(x))...); (v..., 1e-19 * abs(v[1]), 1e-19 * abs(v[2])))
            _tabulate!(edges, pieces, states, Float64(_TW_LEFT), Float64(_TW_RIGHT), Tuple{BigFloat, Int}[]; rel = true, width = 0.5)
            xs, ws = _TW_GAUSS
            m = zeros(BigFloat, 5)
            for k in 1:count, (t, h) in zip(xs, ws)
                x = _TW_LEFT + (k - big(1) / 2 + t / 2) * w
                g, e = _tw_log(β, all_at(x)...)
                m .+= (e * exp(g) * h * w / 2) .* x .^ (0:4)
            end
            abs(m[1] - 1) < 1e-20 || error("The density for β = $β integrates to 1 + $(Float64(m[1] - 1)).")
            μ = m[2]
            v = m[3] - μ^2
            moments = (μ, v, (m[4] - 3μ * m[3] + 2μ^3) / v^(big(3) / 2), (m[5] - 4μ * m[4] + 6μ^2 * m[3] - 3μ^4) / v^2 - 3)
            (edges, pieces, Float64.(moments))
        end
    end
end
# The laws beyond the table
function _tw_tails(β)
    series = _tw_series(Float64)
    function left(x)
        # Beyond 2^40 the O(|x|^(3/2)) correction is below one ulp.
        # Divide first so log F survives as long as it fits in Float64.
        if x < -0x1p40
            a = x / (β == 2 ? 12 : 24)
            l = (a * x) * x
            return l, (3a) * x, 4eps() * abs(l), Inf
        end
        v = _tw_log(β, series(-x)...)
        return (v..., 4eps() * abs(v[1]), 4eps() * abs(v[2]))
    end
    right(x) = setprecision(BigFloat, 160) do
        v = Float64.(_tw_log(β, _tw_airy(big(x))...))
        (v..., eps() * abs(v[1]), eps() * abs(v[2]))
    end
    return LawTail{Float64}(-Inf, Float64(_TW_LEFT), left, -Inf), LawTail{Float64}(Float64(_TW_RIGHT), Inf, right, 0.0)
end
const _TW_KEY = "tracy_widom"
const _TW = Ref{Any}(nothing)
const _TW_LOCK = ReentrantLock()
function _tracy_widom_data()
    isnothing(_TW[]) || return _TW[]
    return lock(_TW_LOCK) do
        isnothing(_TW[]) || return _TW[]
        d = get(_SHIPPED, _TW_KEY, nothing)
        isnothing(d) && (d = _load(_TW_KEY))
        if isnothing(d)
            d = Float64[]
            for (edges, pieces, moments) in _tracy_widom_build()
                append!(d, moments, length(pieces), edges, reinterpret(Float64, pieces))
            end
            _save(_TW_KEY, d)
        end
        k = 0
        next(n) = (k += n; d[(k - n + 1):k])
        _TW[] = map((1, 2, 4)) do β
            moments = Tuple(next(4))
            n = Int(only(next(1)))
            β => (RealLine(next(n + 1), collect(reinterpret(Piece{Float64}, next(n * _PIECE_SIZE))), _tw_tails(β)...), moments, d)
        end
    end
end
_tracy_widom_of(β) = last(_tracy_widom_data()[β == 4 ? 3 : β])
_tracy_widom_line(β) = _tracy_widom_of(β)[1]
_tracy_widom_moments(β) = _tracy_widom_of(β)[2]
