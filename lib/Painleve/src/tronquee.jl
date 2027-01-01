# The tronquée solutions, each from the tritronquée next to it and the amplitude of one exponential.

"""
    pi_tronquee(s; T=Float64, tol, kernel)

An atlas of a tronquée solution of Painlevé I: `u″ = 6u² - z` with `u ~ +√(z/6)` as `z → +∞`. This holds for a family of solutions with one
parameter, which differ by multiples of `exp(-t) / z^(1/8)`, `t = 4/5 24^(1/4) z^(5/4)`. In the sector `|arg z| < 2π/5` they have no
poles far out, and in general the rest of the plane is full of them. With `T(z)` for [`pi_tritronquee`](@ref) and `ω = exp(2πi/5)`,

    u(z) = ω² T(ωz) + s / (2√π 24^(1/8)) exp(-t) / z^(1/8) (1 + O(1/t)),

and `s` is the Stokes multiplier of the solution that is not fixed by the sector. The solution is real on the real axis
for `s = im/2 + r` with `r` real, and `s = 0` and `s = im` are two rotated tritronquées.

    A = pi_tronquee(im / 2)
    cover!(A, Box(-10.0, 10.0, -10.0, 10.0))

[`pi_tronquee_ray`](@ref) encloses the solution far out on the ray in ball arithmetic.
"""
function pi_tronquee(s::Number; T::Type = Float64, tol = T === Float64 ? 1e-13 : T(10)^-30, kernel = _kernel(T))
    germ_tol, digits = _plane_tolerances(T, tol)
    state, err = _pi_tronquee_origin(s, digits)
    # a exp(-t) / √(dt/dz) bounds the distance from the series, which the median s = im/2 follows most closely.
    a = 1.1 * (abs(ComplexF64(s) - im / 2) + 1 / 2) / (2sqrt(π) * 24^(1 / 8)) * 24^(1 / 8)
    sector = Asymptotic(_PI, 1 / sqrt(6), 1 // 2; amplitude = a, digits = 2digits)
    return _plane_atlas(_PI, zero(T), state, err, (sector,), T, tol, germ_tol, kernel)
end

# (u, u′) at 0. The tritronquée comes in from its series along the ray on which its neighbours oscillate, and goes out along the ray of the
# tronquée to where the square of the exponential does not count. There the exponential is added, and the sum comes back.
# On the way out and on the way back an error grows by exp(t₀) each.
function _pi_tronquee_origin(s, digits)
    C = 4 / 5 * 24^(1 / 4)
    at(t) = (t / C)^(4 / 5)
    t₀ = (digits + 2) * log(10) + log(1 + abs(ComplexF64(s)))
    total = ceil(Int, 3t₀ / log(10)) + 5
    bits = ceil(Int, 3.33 * total) + 64
    return setprecision(BigFloat, bits) do
        tol, order = big(10.0)^-(total + 5), ceil(Int, 1.2total)
        m = Asymptotic(_PI, -1 / sqrt(6), 1 // 2; digits = total + 5)
        x, z₀ = big(at(3t₀ + 15)), big(at(t₀))
        T = PadeTaylor._series_germ(PadeTaylor.AsymptoticSum(m, BigFloat, 0), complex(x))
        ω = cispi(big(2) / 5)
        go(path, state) = liftpath(_PI, complex.(path), state; order, tol, punctures = (big(1e3) * im,)).state
        u, v = go([x, 0, ω * z₀], T.state)
        c = pi_tronquee_ray(-z₀, s; bits)
        number(y) = complex(BigFloat(Nemo.midpoint(real(y))), BigFloat(Nemo.midpoint(imag(y))))
        # `pi_tronquee_ray` is for u″ = 6u² + z, so its derivative is with respect to -z.
        origin = go([z₀, 0], (ω^2 * u + number(c.correction), ω^3 * v - number(c.correction_derivative)))
        return origin, big(10.0)^-digits
    end
end
