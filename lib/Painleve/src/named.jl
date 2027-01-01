# Named solutions, each from its equation and the condition that defines it.

const _PI = ODE(PI(; coordinate = Reflected()))
const _PII = ODE(PII(0))

"""
    pi_tritronquee(; T=Float64, tol, kernel)

The tritronquée of Painlevé I, as a [`Transcendent`](@ref): `u″ = 6u² - z` with `u ~ -√(z/6)` in the sector
`|arg z| < 4π/5`. The formal series gives the charts of that sector out to infinity and the
first germ, and [`cover!`](@ref) grows the rest, through the poles.
"""
pi_tritronquee(; kwargs...) = _named(_pi_tritronquee, "pi_tritronquee()"; kwargs...)
function _pi_tritronquee(; T::Type = Float64, tol = T === Float64 ? 1e-13 : T(10)^-30, kernel = _kernel(T))
    m = Asymptotic(_PI, -1 / sqrt(6), 1 // 2; digits = ceil(Int, -2.3log10(tol)) + 10)
    return Atlas(m; T, tol = T(tol), kernel)
end
_kernel(::Type{Float64}) = PadeKernel(24, 24)
_kernel(::Type) = PadeKernel(32, 32)

"""
    pii_airy(k; T=Float64, tol, germ_tol, kernel, left)

The solution of `q″ = xq + 2q³` with `q ~ k Ai(x)` at `+∞`: Ablowitz–Segur for
`|k| < 1`, Hastings–McLeod for `k = 1`, and with real poles for `|k| > 1`. Its atlas reaches from the
tail to `left`. Grow it with [`cover!`](@ref): along the real axis for the real poles, for example
`cover!(u, Segment(left, -60.0))` with both ends complex, and over a box for the others.

Tolerances are absolute, and at the first germ `q` itself is as small as the tolerance of the tail. So
the way to `left`, where `q` has grown to its natural size, has a germ tolerance of its own, relative to
the first `q`, in arithmetic wide enough for it. For `k` just above 1 the solution first follows Hastings–McLeod,
which repels its neighbours by `1/(k² - 1)` until the first pole. Then `left` lies just before that pole, and the way
there is more accurate by that factor.
"""
pii_airy(k::Real; T::Type = Float64, kwargs...) = _airy_named((; kw...) -> _pii_airy(k; kw...), "pii_airy($k)", k; T, kwargs...)
function _pii_airy(k::Real; T::Type = Float64, tol = T === Float64 ? 1e-13 : T(10)^-34,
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
    head = _airy_head(k, left, digits, bits, tol)
    c = argmin(c -> abs(center(c) - left), head.charts)
    x = T(real(center(c)))
    return x, setprecision(() -> germ_at(_PII, c, big(x)), BigFloat, bits)
end
# Charts from the tail to `left`, whose errors are relative to the solution
function _airy_head(k, left, digits, bits, tol)
    return setprecision(BigFloat, bits) do
        g = pii_airy_tail(big(k); rtol = big(10.0)^-ceil(Int, digits))
        A = _airy_atlas(Germ(g.z, g.state; error = g.error), big(tol), g.error, PadeKernel(48, 48))
        report = cover!(A, Segment(complex(g.z), complex(big(left))); maxcharts = 1000, tasks = 1)
        iscovered(report) || error("No charts from the tail to x = $left: $(report.reason).")
        A
    end
end
_wider(::Type{ComplexF64}, u) = Complex(PadeTaylor.Twofold(real(u)), PadeTaylor.Twofold(imag(u)))
_wider(T::Type, u) = T(u)
_airy_atlas(g, tol, germ_tol, kernel) =
    Atlas(_PII, g; kernel, tol, germ_tol, scale = one(real(g.z)))
# How much of its accuracy a solution above Hastings–McLeod keeps until its first pole
_repulsion(k) = 1 < k^2 < 2 ? Float64(k^2 - 1) : 1.0
# Right of the first pole, which goes to (3 log(k)/2)^(2/3) for large k and to -(3 |log(k² - 1)|/2√2)^(2/3) for k → 1.
_handover(k) = 1 + max(0.0, 1.5log(abs(Float64(k))))^(2 / 3) - (-3log(_repulsion(k)) / sqrt(8))^(2 / 3)

# A solution that decays like k Ai(x): its tail, and the line down to 0 with relative errors, where an atlas has absolute ones
function _airy_named(make, name, k; T::Type = Float64, left = nothing, isreal = true, kwargs...)
    digits = T === Float64 ? 22 : ceil(Int, -log10(eps(T)) / 2) + 4
    bits = max(precision(BigFloat), ceil(Int, 3.33 * (1.8digits + 20)))
    # The first *relative* nonlinear correction is O(k² exp(-2t)/|z|^(3/2)),
    # t = 2 z^(3/2)/3. For large amplitudes even the first pole can be past 10.
    # Keep k exp(-t) below exp(-18) in both Airy reads. The BigFloat head
    # starts farther out, at t >= log|k| + (digits log(10) + log(8))/2.
    cutoff = 18 + log(max(1.0, abs(Float64(k))))
    far = T === Float64 ? max(10.0, cbrt((1.5cutoff)^2)) :
          T(setprecision(() -> pii_airy_tail(big(k); rtol = big(10.0)^-digits).z, BigFloat, bits))
    near = max(0.0, Float64(_handover(k)))
    head = _once() do
        A = _airy_head(k, near, digits, bits, 1e-20)
        function states(y)
            setprecision(BigFloat, bits) do
                x = big(y)
                g = germ_at(_PII, A[owner(A, complex(x))], complex(x))
                u, v = real.(g.state)
                e = 10.0^-digits
                return (u, v, e * abs(u), e * abs(v))
            end
        end
        [(near, far, states, Tuple{BigFloat, Int}[])]
    end
    function tail(x)
        setprecision(BigFloat, bits) do
            g = pii_airy_tail(big(k); x = big(x))
            (g.state..., g.error, g.error)
        end
    end
    right = T === Float64 ? AiryTail(k, T; from = far) : LawTail{T}(far, T(Inf), tail)
    function law(z, turns)
        # k Ai(z) in the sector where it decays. The square of it does not count, and next to the sector's edge the atlas is as good.
        T === Float64 && abs(z) > 12 && abs(angle(z)) < 0.9 || return nothing
        w = ComplexF64(z)
        abs(w) > 1e8 || real(2w * sqrt(w) / 3) > cutoff || return nothing # the power may overflow
        return _airy_sector_state(right, w)
    end
    return _named(make, name; T, ends = Ends(; left, right, better = head, law), types = (typeof(k), k), kwargs...)
end
