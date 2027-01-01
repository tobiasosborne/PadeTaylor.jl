# The Hastings–McLeod and Ablowitz–Segur solutions of Painlevé II in the whole plane.

"""
    hastings_mcleod(; T=Float64, tol, kernel)

The Hastings–McLeod solution of `q″ = xq + 2q³`, the one with `q ~ Ai(x)` as `x → +∞` and
`q ~ √(-x/2)` as `x → -∞`. It is positive and has no poles on the real line, and `exp(-∫ₛ^∞ (x - s) q(x)² dx)` is the
Tracy–Widom distribution `F₂(s)`. It is a [`Transcendent`](@ref), and [`cover!`](@ref) grows its atlas over the plane, whose poles lie in the two
sectors `π/3 < |arg x| < 2π/3`.

    q = hastings_mcleod()
    q(0.0)        # 0.36706155154807…
    cover!(q, Box(-10.0, 10.0, -10.0, 10.0))
    poles(q)

Continuation along the real line leaves it both ways as `exp(2/3 |x|^(3/2))`. So `q(0)` and `q′(0)` come from one boundary value problem
between the two conditions, with enough digits to reach the sectors about the line, and these come from the conditions, out to infinity.

[`hastings_mcleod_left`](@ref) encloses the solution far out on the negative axis in ball arithmetic.
"""
hastings_mcleod(; kwargs...) = _airy_named(_hastings_mcleod, "hastings_mcleod()", 1; kwargs...)
function _hastings_mcleod(; T::Type = Float64, tol = T === Float64 ? 1e-13 : T(10)^-30, kernel = _kernel(T))
    germ_tol, digits = _plane_tolerances(T, tol)
    left = Asymptotic(_PII, -im / sqrt(2), 1 // 2; direction = -1, amplitude = 1 / 2, digits = 2digits)
    line = setprecision(() -> _hastings_mcleod_line(left, digits), BigFloat, ceil(Int, 3.33 * 2digits) + 64)
    return _plane_atlas(_PII, zero(T), derivatives(line, big(0.0), Val(2)), line.correction, (_airy_sector(1), left), T, tol, germ_tol, kernel)
end

"""
    ablowitz_segur(k; T=Float64, tol, kernel)

The Ablowitz–Segur solution of `q″ = xq + 2q³`, the one with `q ~ k Ai(x)` as `x → +∞`, for real `|k| < 1`. On the
real line it has no poles and oscillates as `x → -∞`. [`cover!`](@ref) grows its atlas over the plane. For `k = ±1` it
is [`hastings_mcleod`](@ref), and [`pii_airy`](@ref) has `|k| > 1`, with poles on the real line.

    A = ablowitz_segur(0.5)
    cover!(A, Box(-10.0, 10.0, -10.0, 10.0))

[`ablowitz_segur_connection`](@ref) has the amplitude and the phase of the oscillation at `-∞`.
"""
function ablowitz_segur(k::Real; kwargs...)
    0 < abs(k) < 1 || throw(ArgumentError("Ablowitz–Segur solutions have 0 < |k| < 1. Use `hastings_mcleod` or `pii_airy` for the others."))
    return _airy_named((; kw...) -> _ablowitz_segur(k; kw...), "ablowitz_segur($k)", k; left = T -> _pii_wave_tail(0, (-k, k, 0), T), kwargs...)
end
function _ablowitz_segur(k::Real; T::Type = Float64, tol = T === Float64 ? 1e-13 : T(10)^-30, kernel = _kernel(T))
    germ_tol, digits = _plane_tolerances(T, tol)
    x, g = _airy_state(k, 0.0, digits, ceil(Int, 3.33 * (1.8digits + 20)), 1e-20, T)
    return _plane_atlas(_PII, x, real.(g.state), maximum(abs, g.error), (_airy_sector(k),), T, tol, germ_tol, kernel)
end
# Continuation is good to tol up to log(tol/germ_tol) in the exponent t, and the series from log(1/tol) on.
function _plane_tolerances(T, tol)
    germ_tol = max(T(tol)^2 / 1000, 2^8 * T(eps(typeof(PadeTaylor._widen(zero(T))))))
    return germ_tol, ceil(Int, -log10(Float64(germ_tol))) + 6
end
# k Ai(x) = k exp(-t) / (2√π x^(1/4)) (1 + …), t = 2/3 x^(3/2)
_airy_sector(k) = Asymptotic(_PII, 0, 0; amplitude = 0.3abs(Float64(k)))

# Only one germ, close to the origin. Errors grow as exp(|t|) until a series takes over. From germs farther out a lineage
# would leave its sector and come back, and then they grow twice.
function _plane_atlas(eq, x, state, err, sectors, T, tol, germ_tol, kernel)
    maker = Dispatch(Continuation(kernel), sectors...)
    g = Germ(Complex{T}(x), map(u -> _wider(Complex{T}, u), state); error = T(err))
    A = Atlas(eq, makechart(maker.continuation, eq, g; tol = T(tol), germ_tol, value_scale = one(T));
              maker, tol = T(tol), germ_tol, scale = one(T))
    for m in sectors # out to infinity
        x = 1.0
        while !(PadeTaylor._read_margin(m, x * ComplexF64(m.direction), Float64(tol), 1.0, Float64(eps(T))) > 1)
            x += 0.5
        end
        glue!(A, PadeTaylor._infinity_chart(m, T, T(tol), 1.0, x))
    end
    return A
end

# (q, q′) on the real line to the given number of digits, as one boundary value problem
function _hastings_mcleod_line(left, digits)
    # An error at the left end, exp(-t), decays inwards once more.
    x₀ = -ceil((digits * log(10) / left.C)^(2 / 3))
    l = PadeTaylor._series_germ(PadeTaylor.AsymptoticSum(left, BigFloat, 0), complex(big(x₀)))
    r = pii_airy_tail(big(1); rtol = big(10.0)^-digits)
    # The poles are about as far away as |x|, or 3 near the origin.
    path = BigFloat[x₀]
    while last(path) < r.z
        x = Float64(last(path))
        push!(path, min(r.z, last(path) + (abs(x) < 9 ? 1 : 2)))
    end
    s = spine(_PII, path, real(first(l.state)), r.state[1]; degree = digits + 4, maxiter = 40,
        guess = x -> sqrt(max(zero(x), -x / 2)), jacobian = (z, u, p) -> (z + 6u^2, zero(z)),
        boundary_error = (real(maximum(l.error)), r.error))
    s.correction < big(10.0)^(3 - digits) || error("The line is known only to $(Float64(s.correction)).")
    return s
end
