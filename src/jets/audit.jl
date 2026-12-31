# Is the tape the equation?
#
# A right-hand side is traced once, with recording numbers. The jet then comes
# from the tape. That is the jet of the equation if the function does on numbers
# what it did on the tracer; the docstring of `ODE` states this contract. No
# finite number of evaluations can certify it for an arbitrary Julia function. The
# audit makes a violation hard to miss.
#
# It evaluates the function itself, on plain numbers of the type of the jet, and
#
#   - compares it with the tape: at the germ, at three points of the computed
#     solution, and at two points off the solution,
#   - puts the computed solution into the equation, at the three points on it.
#
# Where the points lie depends on every digit of the germ and the scale, and not
# on their binary exponents, which keeps the jets covariant.
#
# What it cannot see: a difference below about √eps relative to the size of the
# terms, a difference that vanishes at all six points, and a change that happens
# after the audit. The first two are shown in `test/jets/audit.jl`.
#
# When: `jet` audits every jet. So does `jet!` for numbers that are not machine
# numbers. For those it audits the first jet, and again whenever a germ leaves the
# neighbourhood of the last audited one.

"The germs near an audited one: closer than its scale in `z`, and than half the size of the solution in its state."
mutable struct Neighbourhood{T, S}
    centre::T
    radius::S       # infinite as long as there is none
    scaled::Bool    # whether the state is a `TaylorState`
    const state::Vector{T}
    const reach::Vector{S}
end
Neighbourhood{T, S}(m::Int) where {T, S} = Neighbourhood{T, S}(zero(T), boundless(S), false, zeros(T, m), zeros(S, m))
boundless(::Type{S}) where {S <: AbstractFloat} = S(Inf)
boundless(::Type{S}) where {S} = zero(S) # not used

@inline extent(x::Real) = abs(x)
@inline extent(z::Complex) = max(abs(real(z)), abs(imag(z)))

@inline function covers(a::Neighbourhood, c, u, scaled::Bool, R)
    isinf(a.radius) && return true
    near = (extent(c - a.centre) <= a.radius) & (abs(R) <= 2 * a.radius) & (scaled == a.scaled)
    near &= !scaled | (2 * abs(R) >= a.radius)
    length(u) == length(a.state) || return false
    @inbounds for j in eachindex(u)
        near &= extent(u[j] - a.state[j]) <= a.reach[j]
    end
    return near
end

"Audit the jet that `ws` has just computed, and remember where."
@noinline function audit!(ws, p::Point{T, S}, u, scaled::Bool) where {T, S}
    w, a = ws.buffers, ws.audited
    ws.checked[] = false
    D = lowest(shape(ws.listed))
    audit(w, ws.listed, ws.problem, p, T[u...], scaled) || return
    a.centre, a.radius, a.scaled = p.centre, abs(shift(p.mantissa, p.exponent)), scaled
    for j in eachindex(a.state)
        c, d = D == 1 ? (j, 0) : (1, j - 1)
        a.state[j] = u[j]
        a.reach[j] = unit(S, size_binade(w.jets[c], D) - 1 - (scaled ? 0 : d * p.exponent))
    end
    ws.checked[] = true
    return
end

"The binary exponent of the largest of the coefficients that the germ determines at once."
size_binade(jet, D::Int) = maximum(k -> binary_exponent(jet[k]), 1:min(D + 1, length(jet)))
binary_exponent(x::Number) = binade(x)
binary_exponent(x::BigFloat) = iszero(x) ? NO_BINADE : exponent(x) + 1
binary_exponent(z::Complex{BigFloat}) = max(binary_exponent(real(z)), binary_exponent(imag(z)))

"""
Whether the function had a value at the germ to compare with. The author's
formula has no units, so it may overflow or underflow where the tape does not.
Then the next germ is audited as well. A disagreement throws `InconsistentRHS`.
"""
@noinline function audit(w::Buffers{T, S}, ops::Listed, @nospecialize(problem::Problem), p::Point, u::Vector{T}, scaled::Bool) where {T, S}
    s = shape(ops)
    D = lowest(s)
    v = scaled ? T[from_scaled(u[j], D == 1 ? 0 : j - 1, p) for j in eachindex(u)] : u
    all(is_finite, v) || return false
    comparable = compare(w, ops, problem, p, v) !== nothing
    points = Scatter(foldl(mix, map(digits_of, v); init = mix(digits_of(p.centre), digits_of(p.mantissa))))
    reach = audited_disc(w.jets, D, S)
    for i in 1:5
        t = reach * next!(points, S)
        q = Point{T, S}(p.centre + t * shift(p.mantissa, p.exponent), p.mantissa, p.exponent)
        x = states_at(w.jets, s, t, p, w.order)
        if i > 3 # off the solution
            for j in eachindex(x)
                c, d = D == 1 ? (j, 0) : (1, j - 1)
                e = T <: MachineNumber ? size_binade(w.jets[c], D) : 0
                x[j] += shift(convert(T, next!(points, S)), (e == NO_BINADE ? 0 : e) - d * p.exponent)
            end
        end
        all(is_finite, x) || continue
        values = compare(w, ops, problem, q, x)
        i <= 3 && values !== nothing && check_residual(w, ops, problem, q, t, values)
    end
    return comparable
end
from_scaled(x, j::Int, p::Point) = shift(times_rising(x, 0, j) / p.mantissa^j, -j * p.exponent)

"The state of the solution at `t`, as derivatives in `z`, from the coefficients up to order `n`."
function states_at(jets::Vector{Vector{T}}, s, t, p::Point, n::Int) where {T}
    return map(1:max(s...)) do i
        c, j = lowest(s) == 1 ? (i, 0) : (1, i - 1)
        shift(scaled_derivative(jets[c], j, t, n) / p.mantissa^j, -j * p.exponent)
    end
end
"`(d/dt)^j` of the polynomial with coefficients `U`, cut at order `n`."
function scaled_derivative(U::Vector{T}, j::Int, t, n::Int) where {T}
    y = times_rising(U[n + 1], n - j, j)
    for k in (n - 1):-1:j
        y = muladd(y, t, times_rising(U[k + 1], k - j, j))
    end
    return y
end

"What a function throws where it has no value."
const OutsideDomain = Union{AnalysisError, DomainError, DivideError, OverflowError, InexactError, ArgumentError}

"""
The values of the function at a point, after comparing them with the tape, or
`nothing` where one of the two has none. That says nothing about the trace.
"""
@noinline function compare(w::Buffers{T}, ops::Listed, @nospecialize(problem::Problem), q::Point, x::Vector{T}) where {T}
    values = try
        set_lead!(w, shape(ops), x, false, q)
        balance!(w, ops, q)
        in_range(T, w.bound.units) && in_range(T, w.bound.binades) || return nothing
        evaluate_rhs(problem, problem.rhs.f, q.centre, Tuple(x))::Tuple
    catch err
        err isa OutsideDomain ? (return nothing) : rethrow()
    end
    all(is_finite, values) || return nothing
    for l in eachindex(w.jets)
        i = outputs(ops)[l]
        recorded = shift(w.table[table_pad(T) + 1, i], w.bound.units[i])
        is_finite(recorded) || continue
        agree(recorded, values[l], magnitude(w, i, recorded)) || throw(
            InconsistentRHS("at z = $(q.centre) the right-hand side gives $(values[l]) for component $l, but its trace gives $recorded")
        )
    end
    return values
end
# Half of the exponent range leaves room for one product of any two values.
in_range(::Type{T}, exponents) where {T <: MachineNumber} =
    all(e -> e == NO_BINADE || abs(e) <= exponent(floatmax(scalartype(T))) ÷ 2, exponents)
in_range(::Type{T}, exponents) where {T <: Number} = true

# The size of the terms that make up node `i`, which its own value may hide by
# cancellation. The value exceeds the unit after a division by a component that
# is small beside its derivative. Types without units have the node values.
magnitude(w::Buffers{T}, i, value) where {T <: MachineNumber} = max(unit(scalartype(T), w.bound.units[i]), abs(value))
magnitude(w::Buffers{T}, i, value) where {T <: Floating} = maximum(abs, view(w.table, 1, :))
magnitude(w::Buffers, i, value) = nothing

# Exact, unless a constant of the author made the right-hand side a float.
agree(x::Number, y::Number, ::Nothing) = y isa Floating ? isapprox(x, y; rtol = sqrt(eps())) : x == y
agree(x::T, y::Number, size::Real) where {T <: Floating} = abs(x - y) <= sqrt(eps(scalartype(T))) * size

"""
How far from the germ the solution is known from its jet: where the terms fall by
a factor of four per order, by the root test on the coefficients, and no further
than half the scale. A power of two. An exact type needs no tail to be small.
"""
function audited_disc(jets::Vector{Vector{T}}, D::Int, ::Type{S}) where {T, S}
    T <: Floating || return one(S) / 2
    growth = 0
    for U in jets
        e = size_binade(U, D)
        e == NO_BINADE && continue
        for k in 1:(length(U) - 1)
            f = binary_exponent(U[k + 1])
            f == NO_BINADE || (growth = max(growth, cld(f - e, k)))
        end
    end
    return ldexp(one(S), -max(1, 2 + growth))
end

# The residual u⁽ᴰ⁾ - f(z, u, …) of the truncated solution, in units of R^{-D}. What
# the truncation leaves is judged by cutting the jet once more, a quarter
# earlier: beyond its last term the series falls at least as fast. Not for
# functions with branches in the complex plane, whose principal value may leave the
# branch of the germ, and not for jets too short to tell a tail from an error.
check_residual(w::Buffers, ops, problem, q, t, values) = nothing
@noinline function check_residual(w::Buffers{T, S}, ops::Listed, @nospecialize(problem::Problem), q::Point, t, values::Tuple) where {T <: Floating, S}
    s, n = shape(ops), w.order
    D = lowest(s)
    n - D >= 12 || return
    T <: Complex && any(op -> op isa Union{Integ, Pow, Sqrt}, ops.ops) && return
    any(U -> size_binade(U, D) == NO_BINADE, w.jets) && return
    sizes = [magnitude(w, i, zero(T)) for i in outputs(ops)] # before the table is used again
    m = n - max(2, n ÷ 4)
    x = states_at(w.jets, s, t, q, m)
    all(is_finite, x) || return
    shorter = try
        evaluate_rhs(problem, problem.rhs.f, q.centre, Tuple(x))::Tuple
    catch err
        err isa OutsideDomain ? (return) : rethrow()
    end
    rate(y) = shift(convert(T, y) * q.mantissa^D, D * q.exponent)
    for c in eachindex(w.jets)
        left, cut = scaled_derivative(w.jets[c], D, t, n), scaled_derivative(w.jets[c], D, t, m)
        right = rate(values[c])
        size = max(abs(left), abs(right), abs(rate(sizes[c])))
        tail = 16 * (abs(left - cut) + abs(right - rate(shorter[c]))) + 16 * S(n)^D * size / S(4)^(n - D + 1)
        allowed = tail + sqrt(eps(S)) * size
        isfinite(allowed) || continue
        abs(left - right) <= allowed || throw(
            InconsistentRHS("the jet of component $c does not solve the equation at z = $(q.centre), where the residual is $(abs(left - right)) relative to terms of size $size")
        )
    end
    return
end

# --- Points that nobody can guess without the germ ---------------------------

"A sequence of numbers in ±[1/4, 1) from a seed, by the generator SplitMix64."
mutable struct Scatter
    state::UInt64
end
function next!(points::Scatter, ::Type{S}) where {S}
    points.state += 0x9e3779b97f4a7c15
    h = scramble(points.state)
    m = 256 + Int(h % 768) # few digits, to keep exact numbers short
    return one(S) * (isodd(h >> 32) ? m : -m) / 1024
end
function scramble(h::UInt64)
    h = (h ⊻ (h >> 30)) * 0xbf58476d1ce4e5b9
    h = (h ⊻ (h >> 27)) * 0x94d049bb133111eb
    return h ⊻ (h >> 31)
end
mix(a::UInt64, b::UInt64) = scramble(a + 0x9e3779b97f4a7c15 + 31 * b)

"The digits of a number, without its binary exponent."
digits_of(x::Number) = UInt64(0)
digits_of(x::T) where {T <: Base.IEEEFloat} = iszero(x) ? UInt64(0) : reinterpret(UInt64, Float64(significand(x)))
digits_of(x::BigFloat) = iszero(x) ? UInt64(0) : reinterpret(UInt64, Float64(significand(x)))
digits_of(x::Rational) = mix(numerator(x) % UInt64, denominator(x) % UInt64)
digits_of(z::Complex) = mix(digits_of(real(z)), digits_of(imag(z)))
