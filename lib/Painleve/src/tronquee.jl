# The tronquée solutions, each from a power at infinity and the amplitude of one exponential.

"""
    tronquee(eq, c, α, h; ray=1, T=Float64, tol, kernel)

An atlas of a tronquée solution of `u″ = f(z, u, u′)`: `u ~ c z^α` along the direction `ray`, where the neighbours of this solution differ from
it by real exponentials. The condition holds for a family with one parameter, `h`:

    u = (R₊ + R₋)/2 + h δ (1 + O(δ)),     δ ~ z^ρ exp(-t), t = C z^β,

where `R₊` and `R₋` are the solutions with the same power along the next rays on either side on which neighbours oscillate. That singles each of them
out, and both have it along `ray` as well. `δ` solves the equation linearised at the series, and its
coefficient is 1 in powers of `|z|` along the ray. For a real equation and a real `c z^α`, real `h` gives the real solutions.

See [`pi_tronquee`](@ref), [`pii_tronquee`](@ref) and [`piv_tronquee`](@ref) for those of the Painlevé equations.
"""
function tronquee(eq::ODE{2}, c::Number, α::Union{Integer, Rational}, h::Number; ray::Number = 1, T::Type = Float64,
                  tol = T === Float64 ? 1e-13 : T(10)^-30, kernel = _kernel(T))
    germ_tol, digits = _plane_tolerances(T, tol)
    x, state, err, size = _tronquee_germ(eq, c, α, ComplexF64(ray) / abs(ray), h, digits)
    # The distance from the sum of the series, a exp(-t) / √|dt/dz|, with half of a Stokes jump for the truncation at the least term
    sector = Asymptotic(eq, c, α; direction = ray, amplitude = size, digits = 2digits)
    return _plane_atlas(eq, Complex{T}(x), state, err, (sector,), T, tol, germ_tol, kernel)
end

# A point and the state there. R₊ and R₋ come in from their series along the rays where their neighbours oscillate, to the distance with t = t₀, and turn to the
# ray of the tronquée. There t₀ is so large that the square of the exponential does not count. The exponential is added, and the sum comes
# in. An error grows by exp(t₀) while turning and again on the way in.
function _tronquee_germ(eq, c, α, ray, h, digits)
    t₀ = (digits + 2) * log(10) + 2log(1 + abs(ComplexF64(h)))
    total = ceil(Int, 3t₀ / log(10)) + 8
    bits = ceil(Int, 3.33 * total) + 64
    return setprecision(BigFloat, bits) do
        family = Asymptotic(eq, c, α; direction = ray, amplitude = 1, digits = digits + 10)
        ray = family.direction # with all digits
        β, C = Float64(family.β), family.C
        at(t) = big((t / C)^(1 / β))
        order, tol = ceil(Int, 1.2total), big(10.0)^-total
        move(path, state; kw...) = liftpath(eq, Complex{BigFloat}.(path), state; order, tol, punctures = (big(1e3) * im * ray,), kw...).state
        r = at(t₀)
        # If c = 0, the solution without the exponential is zero.
        sides = iszero(c) ? ((zero(r), zero(r)), (zero(r), zero(r))) :
            fetch.(map(s -> Threads.@spawn(_neighbour(eq, c, α, ray, s, family.β, at(3t₀ + 15), r, total, bits, move)), (1, -1)))
        z = r * ray
        δ, λ = _decaying(family, eq, z)
        half = abs(sides[1][1] - sides[2][1]) / 2abs(δ)
        state = ((sides[1][1] + sides[2][1]) / 2 + h * δ, (sides[1][2] + sides[2][2]) / 2 + h * λ * δ)
        t = PadeTaylor._boutroux(family, z)
        size = 1.2 * Float64((abs(h) + 2half) * abs(δ) * exp(big(t.r)) * sqrt(big(abs(t.dt)))) + 1e-3
        # In towards the origin, as long as the solution stays near its power. A pole there is not in the way of a germ before it.
        x, divides = r, !isnothing(PadeTaylor._divisors(eq))
        while x > 0
            y = x > 2 ? x - 1 : zero(x)
            next = try
                move([x * ray, y * ray], state; maxcharts = 200) # a path into a pole takes ever smaller steps
            catch e
                e isa Union{PadeTaylor.SingularGerm, PadeTaylor.JetOverflow, PadeTaylor.KernelFailure, ErrorException} || rethrow()
                break
            end
            all(isfinite, next) && abs(next[1]) < 3 + 3abs(c) * max(1, abs(y))^Float64(α) && (!divides || abs(next[1]) > 1e-2) || break
            x, state = y, next
        end
        return x * ray, state, big(10.0)^-digits, size
    end
end

# The state at r ray of the solution that the next ray on the side s = ±1 singles out. Two of these run at the same time.
function _neighbour(eq, c, α, ray, s, β, far, r, total, bits, move)
    return setprecision(BigFloat, bits) do
        turn(x) = ray * cispi(big(s * x) / (2β)) # x = 1 is the ray where neighbours oscillate
        # The same branch of the power, which `Asymptotic` takes at its principal value at the direction
        b = big(1.0) * c * exp(im * s * big(π) / (2β) * big(α)) * Complex{BigFloat}(ray)^big(α) / Complex{BigFloat}(turn(1))^big(α)
        m = Asymptotic(eq, b, α; direction = turn(1), digits = total)
        g = PadeTaylor._series_germ(PadeTaylor.AsymptoticSum(m, BigFloat, 0), turn(1) * far)
        return move([g.z; [r * turn(x) for x in (1, 0.75, 0.5, 0.25, 0)]], g.state)
    end
end

# The solution δ ~ z^ρ exp(-t) of the linearised equation at z, and δ′/δ. Here λ = δ′/δ solves λ′ + λ² = ∂f/∂u + ∂f/∂u′ λ, which has a formal
# solution in powers of z^(-1/2q).
function _decaying(m::Asymptotic, eq, z)
    f = PadeTaylor._formula(eq.rhs)
    q = 2 * m.q
    b = gcd(2 * m.b, Int(q * m.β))
    # In powers of 1/t the least term is at about |t|. Half as many are enough, as the terms of λ are about n!/(2t)ⁿ.
    N = ceil(Int, 0.6 * PadeTaylor._boutroux(m, z).r * q * m.β / b) + 8
    extra = 8 # what is lost at the end when leading terms are dropped
    N += extra
    W = Complex{BigFloat}
    Formal = PadeTaylor.Formal
    series(v, step, c) = (out = zeros(W, N); for (k, x) in enumerate(c); i = (k - 1) * step + 1; i <= N && (out[i] = x); end; Formal(v, b, out))
    if iszero(m.coefficients[1])
        u = series(0, 1, [zero(W)])
    else
        u = series(-2 * m.a, 2 * m.b ÷ b, m.coefficients)
    end
    zs = series(-q, 1, [one(W)])
    v = PadeTaylor._ddz(u, q)
    ε = eps(BigFloat)^(1 // 3) # the error of the difference quotients is ε²
    shift(x, w) = Formal(w.v, b, [x * ε * y for y in w.c])
    # steps relative to the leading order
    one_u = series(iszero(m.coefficients[1]) ? 0 : -2 * m.a, 1, [one(W)])
    one_v = series(one_u.v + q, 1, [one(W)])
    fu = ((f(zs, u + shift(1, one_u), v) - f(zs, u + shift(-1, one_u), v)) / 2ε) / one_u
    fv = ((f(zs, u, v + shift(1, one_v)) - f(zs, u, v + shift(-1, one_v))) / 2ε) / one_v
    # ∂f/∂u = t′² at the leading order. What the difference quotients leave before that is rounding. The same holds for ∂f/∂u′, which is at most of the order of t′.
    from(x, e) = (k = (e - x.v) ÷ b; k <= 0 ? x : Formal(x.v + b * k, b, [x.c[(k + 1):end]; zeros(W, k)]))
    leading = -Int(q * (2 * m.β - 2))
    fu, fv = from(fu, leading), from(fv, leading ÷ 2)
    root = sqrt(fu.c[1])
    zr = W(z)^(inv(big(q)))
    real(root * zr^(-fu.v ÷ 2) * z) < 0 && (root = -root) # so that exp(-∫ root) decays along the ray
    # λ² = fu + fv λ - λ′, one coefficient after the other: each holds the earlier ones, and itself in 2λ₁ and in the first term of fv.
    L = fu.v ÷ 2
    sv, sd = Int((fv.v - L) // b), Int((q - L) // b)
    l, g = zeros(W, N), iszero(sv) ? fv.c[1] : zero(W)
    w = sqrt(fu.c[1] + g * g / 4)
    l[1] = g / 2 + (real(w * conj(root)) > 0 ? -w : w)
    for n in 2:N
        y = fu.c[n]
        n > 2 && (y -= PadeTaylor.conv(l, 2, l, n - 1, n - 2))
        n > sv && (y += iszero(sv) ? PadeTaylor.conv(fv.c, 2, l, n - 1, n - 1) : PadeTaylor.conv(fv.c, 1, l, n - sv, n - sv))
        n > sd && (y += l[n - sd] * (L + b * (n - sd - 1)) / q)
        l[n] = y / (2l[1] - g)
    end
    λ = Formal(L, b, l)
    # The sums up to their least terms
    s = inv(zr)
    parts = [λ.c[j] * s^(λ.v + b * (j - 1)) for j in 1:N]
    first_small = findfirst(j -> λ.v + b * (j - 1) > q, 1:N)
    n = argmin(j -> iszero(parts[j]) ? big(Inf) : abs(parts[j]), first_small:(N - extra))
    logδ = sum(1:(n - 1)) do j
        e = λ.v + b * (j - 1)
        e == q ? λ.c[j] * log(W(z) / W(m.direction)) : parts[j] * z / (1 - big(e) / q)
    end
    return exp(logδ), sum(parts[1:(n - 1)])
end

"""
    pi_tronquee(s; T=Float64, tol, kernel)

A tronquée solution of Painlevé I, as a [`Transcendent`](@ref): `u″ = 6u² - z` with `u ~ +√(z/6)` as `z → +∞`. This holds for a family of solutions with one
parameter, which differ by multiples of `exp(-t) / z^(1/8)`, `t = 4/5 24^(1/4) z^(5/4)`. In the sector `|arg z| < 2π/5` they have no
poles far out, and in general the rest of the plane is full of them. With `T(z)` for [`pi_tritronquee`](@ref) and `ω = exp(2πi/5)`,

    u(z) = ω² T(ωz) + s / (2√π 24^(1/8)) exp(-t) / z^(1/8) (1 + O(1/t)),

and `s` is the Stokes multiplier of the solution that is not fixed by the sector. The solution is real on the real axis
for `s = im/2 + r` with `r` real, and `s = 0` and `s = im` are two rotated tritronquées.

    A = pi_tronquee(im / 2)
    cover!(A, Box(-10.0, 10.0, -10.0, 10.0))

[`pi_tronquee_ray`](@ref) encloses the solution far out on the ray in ball arithmetic.
"""
pi_tronquee(s::Number; kwargs...) = _named((; kw...) -> _pi_tronquee(s; kw...), "pi_tronquee($s)"; isreal = imag(s) == 1 // 2, types = typeof(s), kwargs...)
_pi_tronquee(s; kwargs...) = tronquee(_PI, 1 / sqrt(6), 1 // 2, (big(s) - big(im) / 2) / (2sqrt(big(π)) * big(24)^(1 // 8)); kwargs...)

"""
    pii_tronquee(α, k; T=Float64, tol, kernel)

A solution of Painlevé II, as a [`Transcendent`](@ref), `u″ = 2u³ + zu + α`, that decays as `z → +∞`: `u ~ -α/z`, and along this ray it differs by `k Ai(z)` from
the mean of the two tritronquées with this condition. Real `α` and `k` give the real ones. In the sector `|arg z| < π/3` they have no poles far
out. For `α = 0` they are the solutions with `u ~ k Ai(z)`: see [`hastings_mcleod`](@ref) and [`ablowitz_segur`](@ref). The Stokes
multipliers, as [`stokes`](@ref) numbers them, are `(-k + i sin πα, k + i sin πα, 0)`.

    A = pii_tronquee(1 / 3, 0.7)
    cover!(A, Box(-10.0, 10.0, -10.0, 10.0))
"""
pii_tronquee(α::Number, k::Number; kwargs...) = _tronquee_named((; kw...) -> _pii_tronquee(α, k; kw...), "pii_tronquee($α, $k)", (α, k), (-k + im * sinpi(α), k + im * sinpi(α), 0); kwargs...)
_pii_tronquee(α, k; kwargs...) = tronquee(ODE(PII(α)), -α, iszero(α) ? 0 : -1, big(k) / (2sqrt(big(π))); kwargs...)


"""
    pii_tronquee_left(α, h; T=Float64, tol, kernel)

A solution of Painlevé II, as a [`Transcendent`](@ref), `u″ = 2u³ + zu + α`, with `u ~ √(-z/2)` as `z → -∞`. Along this ray it differs by
`h |z|^(-1/4 + 3α/2) exp(-t)`, `t = 2√2/3 |z|^(3/2)`, from the mean of the two tritronquées with this condition. Real `α` and `h` give the real
solutions, and `α = h = 0` is [`hastings_mcleod`](@ref). In the sector `|arg(-z)| < π/3` they have no poles far out. For `u ~ -√(-z/2)` take
`-u` and `-α`. The Stokes multipliers, as [`stokes`](@ref) numbers them, are `(-exp(-iπα), exp(iπα), i sin πα + i K h)` with
`K = 2^(7/4 - 5α/2) π / Γ(1/2 - α)`. For non-half-integral α this follows from Kapaev’s matching theorem. See [`pii_left_stokes`](@ref).
"""
pii_tronquee_left(α::Number, h::Number; kwargs...) = _tronquee_named((; kw...) -> _pii_tronquee_left(α, h; kw...), "pii_tronquee_left($α, $h)", (α, h), nothing; kwargs...)
_pii_tronquee_left(α, h; kwargs...) = tronquee(ODE(PII(α)), -im / sqrt(big(2)), 1 // 2, h; ray = -1, kwargs...)

"""
    piv_tronquee(α, β, h; c=-2, power=1, T=Float64, tol, kernel)

A tronquée solution of Painlevé IV, as a [`Transcendent`](@ref), `u″ = u′²/2u + 3u³/2 + 4zu² + 2(z² - α)u + β/u`, by its behaviour at infinity:

- `c = -2`: `u ~ -2z` as `z → +∞`, where the solutions differ by multiples of `z^(-2α) exp(-z²)`. See [`piv_tronquee_products`](@ref),
- `c = -2//3`: `u ~ -2z/3` along `arg z = π/4`, where they differ by `exp(-|z|²/√3)`. See [`piv_diagonal_products`](@ref),
- `c = ±√(-β/2)`, `power = -1`: `u ~ c/z` as `z → +∞`, with `exp(-z²)`, for `β ≠ 0`. See [`piv_small_products`](@ref).

`h` is the multiple, measured from the mean of two tritronquées as in [`tronquee`](@ref). There are no poles far out within `π/4` of the ray.

    A = piv_tronquee(1 // 3, -2 // 9, 0.2)
    cover!(A, Box(-5.0, 5.0, -5.0, 5.0))
"""
function piv_tronquee(α::Number, β::Number, h::Number; c::Number = -2, power::Integer = 1, kwargs...)
    allowed = power == 1 ? (c == -2 || abs(c + 2 / 3) < 1e-12) : power == -1 && !iszero(β) && abs(2c^2 + β) < 1e-12 * abs(β)
    allowed || throw(ArgumentError("The powers are u ~ -2z, u ~ -2z/3 (`power = 1`) and u ~ ±√(-β/2)/z (`power = -1`, β ≠ 0)."))
    ray = power == 1 && c != -2 ? cispi(1 / 4) : 1
    options = c == -2 && power == 1 ? "" : "; c = $c, power = $power"
    name = "piv_tronquee($α, $β, $h$options)"
    # Substitution of u = a z leaves a(3a+2)(a+2) = 0, α = 0,
    # β = -a²/2. Both adjacent sums then equal this polynomial. Its
    # exact germs let the atlas start again across the apparent 0/0 at z=0.
    if power == 1 && iszero(h) && iszero(α)
        a = c == -2 ? -2//1 : -2//3
        if β == -a^2/2
            x = _rational_x()
            s = _rational_solution(:PIV, (0, -a^2/2), a*x, one(x))
            return _closed(name, s; kwargs...)
        end
    end
    return _tronquee_named((; kw...) -> tronquee(ODE(PIV(α, β)), c, power, h; ray, kw...), name, (α, β, h, c), nothing; isreal = ray == 1 && all(isreal, (α, β, h, c)), kwargs...)
end
function _tronquee_named(make, name, arguments, stokes; isreal = all(Base.isreal, arguments), kwargs...)
    left = isnothing(stokes) ? nothing : T -> _pii_wave_tail(arguments[1], stokes, T)
    return _named(make, name; ends = Ends(; left), isreal, types = typeof.(arguments), kwargs...)
end
# The oscillation of a solution of P II as x → -∞, from its Stokes multipliers, if it has no real poles far out
function _pii_wave_tail(α, s, ::Type{T}) where {T}
    real(1 + s[1] * s[2]) > 1e-3 || return nothing
    isreal(α) || return nothing
    m = @with ESTIMATED => true setprecision(() -> WaveTail(PII(_exact(α)), map(x -> Nemo.AcbField(320)(x), s); order = 14, bits = 320), BigFloat, 320)
    return _wave_law(z -> (@with ESTIMATED => true germ_at(m, z)), -1, T)
end
_exact(x::Rational) = x
_exact(x::Integer) = x
_exact(x::Number) = big(x)
# The tail by a maker of waves, from where its error is below the rounding of T, or below `enough`
function _wave_law(m, side, ::Type{T}, limit = zero(T); from = 8.0, enough = 0) where {T}
    function states(x)
        return setprecision(BigFloat, 320) do
            g = m(big(x))
            u, v = real.(g.state)
            (u, v, g.error, g.error)
        end
    end
    while true
        good = try
            s = states(side * from)
            s[3] < max(enough, 2eps(T) * abs(s[1]) + eps(T) / 1000)
        catch e
            e isa DomainError || rethrow()
            false
        end
        good && break
        from *= 1.25
        from < 1e5 || return nothing
    end
    return side > 0 ? LawTail{T}(T(from), T(Inf), states, limit) : LawTail{T}(T(-Inf), T(-from), states, limit)
end
