# Named solutions, each from its equation and the condition that defines it.

const _PI = ODE((z, u, p) -> 6u^2 - z; order = 2)
const _PII = ODE((x, q, p) -> x * q + 2q^3; order = 2)

"""
    pi_tritronquee(; T=Float64, tol, kernel)

An atlas of the tritronquée of Painlevé I: `u″ = 6u² - z` with `u ~ -√(z/6)` in the sector
`|arg z| < 4π/5`. The formal series gives the charts of that sector out to infinity and the
first germ, and [`cover!`](@ref) grows the rest, through the poles.
"""
function pi_tritronquee(; T::Type = Float64, tol = T === Float64 ? 1e-13 : T(10)^-30, kernel = _kernel(T))
    m = Asymptotic(_PI, -1 / sqrt(6), 1 // 2; digits = ceil(Int, -2.3log10(tol)) + 10)
    return Atlas(m; T, tol = T(tol), kernel)
end
_kernel(::Type{Float64}) = PadeKernel(24, 24)
_kernel(::Type) = PadeKernel(32, 32)

"""
    pii_airy(k; T=Float64, tol, germ_tol, kernel, left)

An atlas of the solution of `q″ = xq + 2q³` with `q ~ k Ai(x)` at `+∞`: Ablowitz–Segur for
`|k| < 1`, Hastings–McLeod for `k = 1`, and with real poles for `|k| > 1`. It reaches from the
tail to `left`. Grow it with [`cover!`](@ref): along the real axis for the real poles, for example
`cover!(A, Segment(left, -60.0))` with both ends complex, and over a box for the others.

Tolerances are absolute, and at the first germ `q` itself is as small as the tolerance of the tail. So
the way to `left`, where `q` has grown to its natural size, has a germ tolerance of its own, relative to
the first `q`, in arithmetic wide enough for it. For `k` just above 1 the solution first follows Hastings–McLeod,
which repels its neighbours by `1/(k² - 1)` until the first pole. Then `left` lies just before that pole, and the way
there is more accurate by that factor.
"""
function pii_airy(k::Real; T::Type = Float64, tol = T === Float64 ? 1e-13 : T(10)^-34,
                  germ_tol = T === Float64 ? 1e-24 : T(tol)^2 * T(10)^23, kernel = T === Float64 ? PadeKernel(20, 20) : PadeKernel(48, 48), left = _handover(k))
    digits = -log10(Float64(germ_tol)) + 4 - log10(_repulsion(k))
    bits = max(precision(BigFloat), ceil(Int, 3.33 * (1.8digits + 20)))
    x, s = _airy_state(k, left, digits, bits, tol, T)
    # Float64 does not have the digits to pass from one side of a pole to the other, so it goes around them
    z = T === Float64 ? complex(x) : x
    return _airy_atlas(Germ(z, map(u -> _wider(typeof(z), real(u)), s.state); error = T(maximum(s.error))), T(tol), T(germ_tol), kernel)
end
# A germ next to `left`, at a point of type T, with a state that is wider than Float64
function _airy_state(k, left, digits, bits, tol, T)
    head = setprecision(BigFloat, bits) do
        g = pii_airy_tail(big(k); rtol = big(10.0)^-ceil(Int, digits))
        A = _airy_atlas(Germ(g.z, g.state; error = g.error), big(tol), g.error, PadeKernel(48, 48))
        report = cover!(A, Segment(complex(g.z), complex(big(left))); maxcharts = 1000, tasks = 1)
        iscovered(report) || error("No charts from the tail to x = $left: $(report.reason).")
        A
    end
    c = argmin(c -> abs(center(c) - left), head.charts)
    x = T(real(center(c)))
    return x, setprecision(() -> germ_at(_PII, c, big(x)), BigFloat, bits)
end
_wider(::Type{ComplexF64}, u) = Complex(PadeTaylor.Twofold(real(u)), PadeTaylor.Twofold(imag(u)))
_wider(T::Type, u) = T(u)
_airy_atlas(g, tol, germ_tol, kernel) =
    Atlas(_PII, g; kernel, tol, germ_tol, scale = one(real(g.z)))
# How much of its accuracy a solution above Hastings–McLeod keeps until its first pole
_repulsion(k) = 1 < k^2 < 2 ? Float64(k^2 - 1) : 1.0
# Right of the first pole, which goes to (3 log(k)/2)^(2/3) for large k and to -(3 |log(k² - 1)|/2√2)^(2/3) for k → 1.
_handover(k) = 1 + max(0.0, 1.5log(abs(Float64(k))))^(2 / 3) - (-3log(_repulsion(k)) / sqrt(8))^(2 / 3)
