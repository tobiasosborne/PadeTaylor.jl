# Atlases of the solutions with closed forms: rational (`rational.jl`) and classical (`classical.jl`).

"""
    equation(s::RationalPainleve; coordinate)

The [`Equation`](@ref) that a rational solution solves, by default in the coordinate that opens its fixed singularities.
"""
function equation(s::RationalPainleve; coordinate = _opening(s.equation))
    E = (; PII, PIII, PIV, PV, PVI)[s.equation]
    return coordinate isa Direct ? E(s.parameters...) : E(s.parameters...; coordinate)
end
_opening(k::Symbol) = k in (:PIII, :PV) ? Exponential() : k === :PVI ? Logistic() : Direct()

"""
    derivatives(s::RationalPainleve, z, Val(2))

The value and the derivative of a rational solution at `z`, in the precision of BigFloat. `s(z)` is the value alone.
"""
function PadeTaylor.derivatives(s::RationalPainleve, z::Number, ::Val{2})
    p, q = numerator(s.value), denominator(s.value)
    bits = precision(BigFloat) + 64 + 8 * max(Nemo.degree(p), Nemo.degree(q), 1)
    C, R = Nemo.AcbField(bits), Nemo.ArbField(bits)
    x = C(R(big(real(z))), R(big(imag(z))))
    at(f) = Nemo.evaluate(f, x)
    a, b = at(p), at(q)
    number(y) = complex(BigFloat(Nemo.midpoint(real(y))), BigFloat(Nemo.midpoint(imag(y))))
    return number(a / b), number((at(Nemo.derivative(p)) * b - a * at(Nemo.derivative(q))) / b^2)
end
(s::RationalPainleve)(z::Number) = first(derivatives(s, z, Val(2)))

_state(s::RationalPainleve, e, ζ) = (c = coordinate(e); z = position(c, big(ζ)); ((u, v) = derivatives(s, z, Val(2)); (u, v * speed(c, z))))
_state(s::ClassicalSolution, e, ζ) = derivatives(s, ζ, Val(2))

# These solutions are unstable: their neighbours leave them like exp(10 |Δζ|) in places, and no germ covers a large box. So the germ
# tolerance is eleven orders below the read tolerance, and where errors have used that up growth takes a fresh germ from
# the closed form. The first one is taken near the origin of the coordinate, where the state is moderate and clear of the values at which the
# equation is singular.
function _closed_atlas(s; T::Type = Float64, tol = T === Float64 ? 1e-13 : T(10)^-30, kernel = T === Float64 ? PadeKernel(22, 22) : PadeKernel(44, 44),
                       germ_tol = T(tol) / T(10)^(T === Float64 ? 11 : 20), at = nothing)
    e = equation(s)
    function bad(ζ)
        u, v = ComplexF64.(_state(s, e, ζ))
        x = abs(u) + abs(v) + (e isa Equation{2} ? 0.0 : inv(abs(u))) + (e isa Union{Equation{5}, Equation{6}} ? inv(abs(u - 1)) : 0.0) +
            (e isa Equation{6} ? inv(abs(u - ComplexF64(position(coordinate(e), ζ)))) : 0.0)
        return isfinite(x) ? x : Inf
    end
    bits = max(precision(BigFloat), 160)
    wide = T === Float64 ? x -> Complex(Twofold(real(x)), Twofold(imag(x))) : Complex{T}
    ulp = T === Float64 ? T(eps(Twofold)) : eps(T)
    function germ(ζ) # Rounding counts as an error: in places one chart multiplies it by 1e9.
        u = setprecision(() -> _state(s, e, ζ), BigFloat, bits)
        return Germ(ζ, wide.(u); error = T.(ulp .* abs.(u)))
    end
    spots = [sqrt(k / 16) * cispi(0.7639320225002103 * k) for k in 1:16]
    first_germ = germ(Complex{T}(isnothing(at) ? argmin(bad, spots) : at))
    return Atlas(ODE(e), first_germ; kernel, tol = T(tol), germ_tol, scale = one(T), maker = Dispatch(Continuation(kernel), Known(germ)))
end

"""
    pii_rational(n; T=Float64, tol, kernel, at)

An atlas of the rational solution of `u″ = 2u³ + zu + n`, from the Yablonskii–Vorob'ev polynomials. It starts at `at`, by default a regular
point with `|z| ≤ 1`. The exact solution is [`rational_pii`](@ref)`(n)`.

    A = pii_rational(5)
    cover!(A, Box(-6.0, 6.0, -6.0, 6.0))
    poles(A)    # 25 simple poles
"""
pii_rational(n; kwargs...) = _closed_atlas(rational_pii(n); kwargs...)
"""
    piii_rational(n, v; T=Float64, tol, kernel, at)

An atlas of the rational solution of P III with the parameters `(4(v + n), 4(n - v), 4, -4)`, from Umemura's polynomials, in `ζ = log z`.
`n` is an integer and `v` rational. The exact solution is [`rational_piii`](@ref)`(n, v)`.
"""
piii_rational(n, v; kwargs...) = _closed_atlas(rational_piii(n, v); kwargs...)
"""
    piv_hermite(m, n; T=Float64, tol, kernel, at)

An atlas of the rational solution of P IV with the parameters `(2m + n + 1, -2n²)`, from the generalised Hermite polynomials, whose
poles form rectangles. The exact solution is [`rational_piv_hermite`](@ref)`(m, n)`.
"""
piv_hermite(m, n; kwargs...) = _closed_atlas(rational_piv_hermite(m, n); kwargs...)
"""
    piv_okamoto(n; T=Float64, tol, kernel, at)

An atlas of the rational solution of P IV with the parameters `(2n + 2, -2/9)` and `u ~ -2z/3`, from Okamoto's polynomials.
The exact solution is [`rational_piv_okamoto`](@ref)`(n)`.
"""
piv_okamoto(n; kwargs...) = _closed_atlas(rational_piv_okamoto(n); kwargs...)
"""
    pv_rational(n, s; T=Float64, tol, kernel, at)

An atlas of the rational solution of P V with the parameters `(s²/2, -(s - n)²/2, n, -1/2)`, from Umemura's polynomials, in `ζ = log z`.
`n` is an integer and `s` rational. The exact solution is [`rational_pv`](@ref)`(n, s)`.
"""
pv_rational(n, s; kwargs...) = _closed_atlas(rational_pv(n, s); kwargs...)
"""
    pvi_rational(n, a=0, b=0; T=Float64, tol, kernel, at)

An atlas of a rational solution of P VI from the Jacobi polynomial of degree `n` with the exponents `a` and `b`, in `ζ = log(z / (1 - z))`.
The exact solution and its parameters are [`rational_pvi`](@ref)`(n, a, b)`.
"""
pvi_rational(n, a = 0, b = 0; kwargs...) = _closed_atlas(rational_pvi(n, a, b); kwargs...)

"""
    pii_classical(n; combination=(1, 0), T=Float64, tol, kernel, at)

An atlas of the solution of `u″ = 2u³ + zu + n - 1/2` by `c₁ Ai + c₂ Bi` with `(c₁, c₂) = combination`, for `n ≥ 1`. The closed form
is [`airy_solution`](@ref)`(n; combination)`. For `α = 0` with the tail `k Ai(x)` see [`pii_airy`](@ref).

    A = pii_classical(2; combination = (1, 0.6 + 0.8im))
    cover!(A, Box(-6.0, 6.0, -6.0, 6.0))
"""
pii_classical(n; combination = (1, 0), kwargs...) = _closed_atlas(airy_solution(n; combination); kwargs...)
"""
    piii_classical(n, ν; combination=(1, 0), T=Float64, tol, kernel, at)

An atlas of a solution of P III by Bessel functions of order about `ν`, in `ζ = log z`. The closed form and the parameters are [`bessel_solution`](@ref)`(n, ν; combination)`.
"""
piii_classical(n, ν; combination = (1, 0), kwargs...) = _closed_atlas(bessel_solution(n, ν; combination); kwargs...)
"""
    piv_classical(n, ν; combination=(1, 0), T=Float64, tol, kernel, at)

An atlas of a solution of P IV by parabolic cylinder functions of order about `ν`. The closed form and the parameters are
[`paraboliccylinder_solution`](@ref)`(n, ν; combination)`.
"""
piv_classical(n, ν; combination = (1, 0), kwargs...) = _closed_atlas(paraboliccylinder_solution(n, ν; combination); kwargs...)
"""
    pv_classical(n, a, b; combination=(1, 0), T=Float64, tol, kernel, at)

An atlas of a solution of P V by Kummer's functions, in `ζ = log z`. The closed form and the parameters are
[`kummer_solution`](@ref)`(n, a, b; combination)`.
"""
pv_classical(n, a, b; combination = (1, 0), kwargs...) = _closed_atlas(kummer_solution(n, a, b; combination); kwargs...)
"""
    pvi_classical(n, a₀, a₃, a₄; combination=(1, 0), T=Float64, tol, kernel, at)

An atlas of a solution of P VI by Gauss's hypergeometric functions, in `ζ = log(z / (1 - z))`. The closed form and the parameters are
[`gauss_solution`](@ref)`(n, a₀, a₃, a₄; combination)`.
"""
pvi_classical(n, a₀, a₃, a₄; combination = (1, 0), kwargs...) =
    _closed_atlas(gauss_solution(n, a₀, a₃, a₄; combination, coordinate = Logistic()); kwargs...)
