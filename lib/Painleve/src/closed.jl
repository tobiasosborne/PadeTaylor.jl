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
    e = _plain(equation(s))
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

# As a `Transcendent`. Far out, near the fixed singularities and wherever its atlas has not been grown, it is read from the closed form.
function _closed(name, s; T::Type = Float64, at = nothing, kwargs...)
    c = coordinate(equation(s))
    function states(z)
        setprecision(BigFloat, max(precision(BigFloat), 160)) do
            w = complex(big(real(z)), big(imag(z)))
            u, v = _physical_state(s, c, w, 0)
            e = eps(BigFloat) * 2.0^64
            (iszero(imag(w)) ? real.((u, v)) : (u, v))..., e * abs(u), e * abs(v)
        end
    end
    self = Ref{Any}()
    everywhere = s isa RationalPainleve # also on the other side of the fixed singularities
    far = everywhere ? Inf : _far(c, equation(s))
    law(z, turns) = (abs(z) > far || iszero(turns) && isreal(z) && abs(z) < 50 || _covers(self[], z, turns)) ? nothing : setprecision(BigFloat, max(precision(BigFloat), 160)) do
        w = complex(big(real(z)), big(imag(z)))
        a, b = _physical_state(s, c, w, turns)
        e = eps(BigFloat) * 2.0^64
        (a, b, e * abs(a), e * abs(b))
    end
    left, right = c isa Direct ? (LawTail{T}(T(-Inf), T(-30), states), LawTail{T}(T(30), T(Inf), states)) :
                  c isa Exponential ? (LawTail{T}(everywhere ? T(-Inf) : zero(T), T(1 // 30), states), LawTail{T}(T(30), T(Inf), states)) :
                  (LawTail{T}(everywhere ? T(-Inf) : zero(T), T(1 // 64), states), LawTail{T}(T(63 // 64), everywhere ? T(Inf) : one(T), states))
    everywhere || ((left, right) = _classical_ends(equation(s), c, states, left, right, T))
    self[] = _named((; kw...) -> _closed_atlas(s; at, kw...), name; T, ends = Ends(; left, right, law), coordinate = c, isreal = _is_real(s), types = (at, parameters(equation(s))...), kwargs...)
    return self[]
end
# The digits that the special functions need grow with the exponents in them, so there is an end to the closed forms.
_far(::Direct, ::Equation{2}) = 200.0
_far(::Direct, ::Equation{4}) = 30.0
_far(::Exponential, ::Equation) = 1000.0
_far(::Logistic, ::Equation) = Inf
# Beyond it, the power that the solution follows, if it is one
function _classical_ends(e, c, states, left, right, ::Type{T}) where {T}
    c isa Logistic && return left, right
    far = T(_far(c, e))
    bounded(t, side) = (l = _power_tail(Equation{_number(e)}(parameters(e)), states, side, T); l isa NoTail ? t : l)
    r = bounded(LawTail{T}(right.lo, far, states), 1)
    c isa Direct || return left, r
    return bounded(LawTail{T}(-far, left.hi, states), -1), r
end
_number(::Equation{K}) where {K} = K
_powers(e::Equation{2}, side) = side < 0 ? [(-im / sqrt(big(2)), 1 // 2), (im / sqrt(big(2)), 1 // 2)] : [(-big(only(parameters(e))), -1)]
function _powers(e::Equation{3}, side)
    γ, δ = parameters(e)[3:4]
    return iszero(γ) || -δ / γ <= 0 ? [] : [(s * sqrt(sqrt(big(-δ / γ))), 0) for s in (1, -1)]
end
_powers(e::Equation{4}, side) = [(big(-2), 1); (-big(2) / 3, 1); (β = parameters(e)[2]; β < 0 ? [(s * sqrt(big(-β) / 2), -1) for s in (1, -1)] : [])]
_powers(e::Equation{5}, side) = [(big(-1), 0)]
"The power law along the real axis that a solution with the given states follows, as a tail, or `NoTail`"
function _power_tail(e, states, side, ::Type{T}) where {T}
    for (c, α) in _powers(e, side)
        try
            m = Asymptotic(ODE(e), c, α; direction = side, amplitude = 1, digits = 24)
            t = _algebraic_tail(m, side, T)
            isnothing(t) && continue
            agree = all((1.0, 1.3)) do r
                x = side * r * t.from
                u, v = states(x)
                a, b = _state(t, x)
                abs(u - a) <= 1e-13 * abs(a) && abs(v - b) <= 1e-11 * (abs(a) + abs(b))
            end
            agree && return t
        catch err
            err isa Union{ArgumentError, DomainError, PadeTaylor.KernelFailure} || rethrow()
        end
    end
    return NoTail{T}()
end
_covers(u, z, turns) = (A = @atomic u.atlas; !isnothing(A) && _place(u, z, turns) in A)
_physical_state(s::RationalPainleve, c, z, turns) = derivatives(s, z, Val(2))
function _physical_state(s::ClassicalSolution, c, z, turns)
    ζ = c isa Direct ? z : locate(c, z) + 2big(π) * turns * im
    u, v = derivatives(s, ζ, Val(2))
    return u, c isa Direct ? v : v / speed(c, z)
end
_is_real(::RationalPainleve) = true
function _is_real(s::ClassicalSolution)
    all(isreal, parameters(equation(s))) || return false
    c = coordinate(equation(s))
    return all(x -> (u = _physical_state(s, c, complex(big(x)), 0)[1]; abs(imag(u)) <= 1e-30 * abs(u)), (0.37, 0.61))
end

"""
    pii_rational(n; T=Float64, tol, kernel, at)

The rational solution of `u″ = 2u³ + zu + n`, from the Yablonskii–Vorob'ev polynomials. It starts at `at`, by default a regular
point with `|z| ≤ 1`. The exact solution is [`rational_pii`](@ref)`(n)`.

    A = pii_rational(5)
    cover!(A, Box(-6.0, 6.0, -6.0, 6.0))
    poles(A)    # 25 simple poles
"""
pii_rational(n; kwargs...) = _closed("pii_rational($n)", rational_pii(n); kwargs...)
"""
    piii_rational(n, v; T=Float64, tol, kernel, at)

The rational solution of P III with the parameters `(4(v + n), 4(n - v), 4, -4)`, from Umemura's polynomials, in `ζ = log z`.
`n` is an integer and `v` rational. The exact solution is [`rational_piii`](@ref)`(n, v)`.
"""
piii_rational(n, v; kwargs...) = _closed("piii_rational($n, $v)", rational_piii(n, v); kwargs...)
"""
    piv_hermite(m, n; T=Float64, tol, kernel, at)

The rational solution of P IV with the parameters `(2m + n + 1, -2n²)`, from the generalised Hermite polynomials, whose
poles form rectangles. The exact solution is [`rational_piv_hermite`](@ref)`(m, n)`.
"""
piv_hermite(m, n; kwargs...) = _closed("piv_hermite($m, $n)", rational_piv_hermite(m, n); kwargs...)
"""
    piv_okamoto(n; T=Float64, tol, kernel, at)

The rational solution of P IV with the parameters `(2n + 2, -2/9)` and `u ~ -2z/3`, from Okamoto's polynomials.
The exact solution is [`rational_piv_okamoto`](@ref)`(n)`.
"""
piv_okamoto(n; kwargs...) = _closed("piv_okamoto($n)", rational_piv_okamoto(n); kwargs...)
"""
    pv_rational(n, s; T=Float64, tol, kernel, at)

The rational solution of P V with the parameters `(s²/2, -(s - n)²/2, n, -1/2)`, from Umemura's polynomials, in `ζ = log z`.
`n` is an integer and `s` rational. The exact solution is [`rational_pv`](@ref)`(n, s)`.
"""
pv_rational(n, s; kwargs...) = _closed("pv_rational($n, $s)", rational_pv(n, s); kwargs...)
"""
    pvi_rational(n, a=0, b=0; T=Float64, tol, kernel, at)

A rational solution of P VI from the Jacobi polynomial of degree `n` with the exponents `a` and `b`, in `ζ = log(z / (1 - z))`.
The exact solution and its parameters are [`rational_pvi`](@ref)`(n, a, b)`.
"""
pvi_rational(n, a = 0, b = 0; kwargs...) = _closed("pvi_rational($n, $a, $b)", rational_pvi(n, a, b); kwargs...)

"""
    pii_classical(n; combination=(1, 0), T=Float64, tol, kernel, at)

The solution of `u″ = 2u³ + zu + n - 1/2` by `c₁ Ai + c₂ Bi` with `(c₁, c₂) = combination`, for `n ≥ 1`. The closed form
is [`airy_solution`](@ref)`(n; combination)`. For `α = 0` with the tail `k Ai(x)` see [`pii_airy`](@ref).

    A = pii_classical(2; combination = (1, 0.6 + 0.8im))
    cover!(A, Box(-6.0, 6.0, -6.0, 6.0))
"""
pii_classical(n; combination = (1, 0), kwargs...) = _closed("pii_classical($n; combination = $combination)", airy_solution(n; combination); kwargs...)
"""
    piii_classical(n, ν; combination=(1, 0), T=Float64, tol, kernel, at)

A solution of P III by Bessel functions of order about `ν`, in `ζ = log z`. The closed form and the parameters are [`bessel_solution`](@ref)`(n, ν; combination)`.
"""
piii_classical(n, ν; combination = (1, 0), kwargs...) = _closed("piii_classical($n, $ν; combination = $combination)", bessel_solution(n, ν; combination); kwargs...)
"""
    piv_classical(n, ν; combination=(1, 0), T=Float64, tol, kernel, at)

A solution of P IV by parabolic cylinder functions of order about `ν`. The closed form and the parameters are
[`paraboliccylinder_solution`](@ref)`(n, ν; combination)`.
"""
piv_classical(n, ν; combination = (1, 0), kwargs...) = _closed("piv_classical($n, $ν; combination = $combination)", paraboliccylinder_solution(n, ν; combination); kwargs...)
"""
    pv_classical(n, a, b; combination=(1, 0), T=Float64, tol, kernel, at)

A solution of P V by Kummer's functions, in `ζ = log z`. The closed form and the parameters are
[`kummer_solution`](@ref)`(n, a, b; combination)`.
"""
pv_classical(n, a, b; combination = (1, 0), kwargs...) = _closed("pv_classical($n, $a, $b; combination = $combination)", kummer_solution(n, a, b; combination); kwargs...)
"""
    pvi_classical(n, a₀, a₃, a₄; combination=(1, 0), T=Float64, tol, kernel, at)

A solution of P VI by Gauss's hypergeometric functions, in `ζ = log(z / (1 - z))`. The closed form and the parameters are
[`gauss_solution`](@ref)`(n, a₀, a₃, a₄; combination)`.
"""
pvi_classical(n, a₀, a₃, a₄; combination = (1, 0), kwargs...) =
    _closed("pvi_classical($n, $a₀, $a₃, $a₄; combination = $combination)", gauss_solution(n, a₀, a₃, a₄; combination, coordinate = Logistic()); kwargs...)
# Parameters of few types, so that one compilation serves many solutions
_plain(e::Equation{K}) where {K} = Equation{K}(_plain(parameters(e)), coordinate(e))
function _plain(p::Tuple)
    exact = all(x -> x isa Union{Integer, Rational} && abs(numerator(x)) < 2^31 && denominator(x) < 2^31, p)
    exact && return map(Rational{Int}, p)
    return all(x -> x isa Union{Float64, Integer} && Float64(x) == x, p) ? map(Float64, p) : p
end
