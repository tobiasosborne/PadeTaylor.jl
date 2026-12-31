# Newton's iteration on whole series, for right-hand sides that are not traced.
#
# The problem is read as a first-order system y⃗′ = F⃗(z, y⃗) with M components
# (y⃗ = (u, u′, …) for an equation of order M). If y⃗ has m correct coefficients,
# solving δ⃗′ = J δ⃗ + (F⃗(y⃗) - y⃗′) to 2m orders and adding δ⃗ gives 2m + 1 correct
# coefficients: Lean `Jets.newton_doubling`. The last step is solved to fewer
# orders: `Jets.newton_partial`. The truncated solve is `Jets.linear_recurrence`,
# and evaluating F on `Local` numbers gives F(y⃗) and J with the property the
# theorem needs: `Jets.SecondOrder` and its closure lemmas. From one coefficient, s steps give 2^{s+1} - 1 (`Jets.doubling_count`).
#
# Cost: one evaluation of F on series of length 2m with M partials, and a solve
# with at most M² (2m)²/2 products, per step. Lengths double, so the whole
# iteration costs at most 4/3 of its last step.

struct NewtonWorkspace{T, P <: Problem} <: JetWorkspace{T}
    problem::P
    order::Int
end
make_workspace(problem::P, ::Opaque, ::Type{T}, n::Int) where {P <: Problem, T} = NewtonWorkspace{T, P}(problem, n)

function jet!(@nospecialize(ws::NewtonWorkspace{T}), centre::Number, state, scale::Number) where {T}
    problem, c, R = ws.problem, convert(T, centre), convert(scalartype(T), scale)
    check_germ(c, R)
    u = initial_values(T, state, (components(problem), order(problem)))
    jets = T <: MachineNumber ? newton_in_range(problem, ws.order, c, u, state isa TaylorState, R) :
        newton_jets(problem, ws.order, c, u, state isa TaylorState, R)
    audit_opaque(problem, jets, c, u, state isa TaylorState, R)
    return shaped(problem, jets)
end
components(::Problem{N}) where {N} = N

function newton_in_range(@nospecialize(problem::Problem), n::Int, c::T, u, scaled::Bool, R::S) where {T <: MachineNumber, S}
    failure = try
        return newton_jets(problem, n, c, u, scaled, R)
    catch err
        err isa Union{RangeLost, JetOverflow, SingularSeries} ? err : rethrow()
    end
    B = T <: Complex ? Complex{BigFloat} : BigFloat
    wide = in_bigfloat(() -> newton_jets(problem, n, B(c), B[v for v in u], scaled, BigFloat(R)), T, failure)
    jets = [map(T, U) for U in wide]
    all(U -> all(is_finite, U), jets) || coefficient_overflow(R)
    return jets
end
@noinline coefficient_overflow(R) = throw(JetOverflow("a coefficient of the jet with scale $R is not representable"))
@noinline function newton_jets(@nospecialize(problem::Problem{N, D}), order::Int, c::T, u, scaled::Bool, R) where {N, D, T}
    y = initial_iterate(T, u, R, scaled && D > 1)
    goal = order + 2 - D # coefficients of u⁽ᴰ⁻¹⁾ that fix the jet
    m = 1
    while m < goal
        n = min(2m, goal - 1)
        y = newton_step(problem, c, R, y, n)
        m = n + 1
    end
    jets = assemble_jets(order, y, R, D) # first, as it reports coefficients out of range
    check_solution(problem, c, R, y)
    return jets
end

"The components at order 0, in units of their own. From Taylor coefficients `U_j = R^j u⁽ʲ⁾/j!` if `scaled`."
function initial_iterate(::Type{T}, u, R, scaled) where {T}
    return map(eachindex(u)) do i
        y = normalised(Series([convert(T, u[i])]))
        if scaled
            for l in 1:(i - 1)
                y = normalised(Series([y.s[0] * l]) / shift(R, -binade(R)), y.e - binade(R))
            end
        end
        y
    end
end

"The scale as a scaled constant."
scale_factor(::Type{T}, R) where {T} = normalised(Series([convert(T, R)]))

"`c + R t` to order `n - 1`."
function variable(c::T, R, n) where {T}
    z = fill(zero(T), max(n, 2))
    z[1], z[2] = c, convert(T, R)
    return normalised(Series(z))
end

"The right-hand sides of the first-order system, with derivatives along all components."
function first_order(@nospecialize(problem::Problem), c::T, R, y::Vector{Scaled{T}}, n; partials::Bool) where {T}
    L, M = Local{T}, length(y)
    blank = nothing_yet(T)
    one_ = Scaled(Series([one(T)]), 0)
    u = [L(pad(y[i], n), partials ? [i == j ? one_ : blank for j in 1:M] : typeof(blank)[]) for i in 1:M]
    z = L(variable(c, R, n), typeof(blank)[])
    values = L[v isa Observed ? entered(v) : convert(L, v) for v in evaluate_rhs(problem, problem.rhs.f, z, Tuple(u))]
    return length(values) == M ? values : [u[2:end]; values]
end
# At least two coefficients, because a single one marks a constant.
function pad(y::Scaled{T}, n) where {T}
    n = max(n, 2)
    return Scaled(Series(T[k <= order(y.s) ? y.s[k] : zero(T) for k in 0:(n - 1)]), y.e)
end

function newton_step(@nospecialize(problem::Problem), c::T, R, y::Vector{Scaled{T}}, n) where {T}
    M = length(y)
    f = first_order(problem, c, R, y, n; partials = true)
    ρ = scale_factor(T, R)
    # units of the components, chosen from the iterate and from R F
    rhs = map(v -> multiply(ρ, v.value), f)
    μ = map((a, b) -> max(size_of(a), size_of(b)), y, rhs)
    residual = map(1:M) do i
        r = pad_series(rhs[i], n, μ[i])
        q = pad_series(y[i], n + 1, μ[i])
        T[r[k + 1] - (k + 1) * q[k + 2] for k in 0:(n - 1)]
    end
    J = [
        isempty(f[i].partials) || is_nothing(f[i].partials[j]) ? T[] : pad_series(multiply(ρ, f[i].partials[j]), n, μ[i] - μ[j])
            for i in 1:M, j in 1:M
    ]
    δ = [fill(-zero(T), n + 1) for _ in 1:M] # adding -0.0 keeps a -0.0 on its side of a branch cut
    for k in 0:(n - 1), i in 1:M # Lean: Jets.linear_recurrence
        s = residual[i][k + 1]
        for j in 1:M
            isempty(J[i, j]) || (s += conv(J[i, j], 1, δ[j], k + 1, k + 1))
        end
        δ[i][k + 2] = entry(s / (k + 1), 0)
    end
    return [normalised(Series(pad_series(y[i], n + 1, μ[i]) + δ[i]), μ[i]) for i in 1:M]
end
size_of(a::Scaled) = all(iszero, a.s) ? NO_BINADE : a.e

"The first `n` coefficients in units of `2^μ`."
function pad_series(a::Scaled{T}, n, μ) where {T}
    return T[k <= order(a.s) ? entry(a.s[k], μ - a.e) : zero(T) for k in 0:(n - 1)]
end

"""
The iteration ends at a fixed point only if `F` is one function, evaluated the
same way every time. So the equation is checked once more on the result.
"""
function check_solution(@nospecialize(problem::Problem), c::T, R, y::Vector{Scaled{T}}) where {T}
    n = order(y[1].s)
    f = first_order(problem, c, R, y, n; partials = false)
    ρ = scale_factor(T, R)
    plain_values = values_at_germ(problem, c, map(at_germ, y))
    M, N = length(y), length(plain_values)
    for i in eachindex(y)
        a = multiply(ρ, f[i].value)
        μ = max(size_of(a), y[i].e)
        p, q = pad_series(a, n, μ), pad_series(y[i], n + 1, μ)
        solved = all(0:(n - 1)) do k
            closely(p[k + 1], (k + 1) * q[k + 2], maximum(abs_or_one, view(p, 1:(k + 1))), k + 1)
        end
        i <= M - N || agrees_with_numbers(f[i].value, plain_values[i - M + N]) ||
            throw(InconsistentRHS("at z = $c the right-hand side gives $(plain_values[i - M + N]) for numbers of type $T, but $(at_germ(f[i])) for series"))
        solved || throw(InconsistentRHS("Newton's iteration did not converge to a solution of the equation at z = $c, so repeated evaluations of the right-hand side disagree"))
    end
    return
end
# The right-hand side on plain numbers, or nothing to compare where it has no value.
function values_at_germ(@nospecialize(problem::Problem), c, u)
    all(is_finite, u) || return ()
    values = try
        evaluate_rhs(problem, problem.rhs.f, c, Tuple(u))
    catch err
        err isa OutsideDomain ? (return ()) : rethrow()
    end
    return all(is_finite, values) ? values : ()
end
agrees_with_numbers(a::Scaled{T}, y) where {T <: Floating} = agree(at_germ(a), y, max(abs(y), unit(scalartype(T), a.e)))
agrees_with_numbers(a::Scaled, y) = agree(at_germ(a), y, nothing)

closely(x, y, size, k) = x == y
closely(x::T, y::T, size, k) where {T <: Floating} = abs(x - y) <= sqrt(eps(scalartype(T))) * k * max(size, one(size))
abs_or_one(x) = true
abs_or_one(x::Floating) = abs(x)

function assemble_jets(n::Int, y::Vector{Scaled{T}}, R, D::Int) where {T}
    return map(1:(length(y) ÷ D)) do c
        u = Vector{T}(undef, n + 1)
        if D == 1
            u .= map(x -> shift(x, y[c].e), y[c].s)
        else
            # u⁽ᴰ⁻¹⁾ determines the rest: U_k = R^{D-1} (y_D)_{k-D+1} / ((k-D+2)⋯k)
            initial_coefficients!(u, y, R, D)
            e = binade(R)
            m = shift(R, -e)^(D - 1)
            for k in D:n
                u[k + 1] = shift(over_rising(y[D].s[k - D + 1] * m, k - D + 1, D - 1), y[D].e + (D - 1) * e)
            end
        end
        all(is_finite, u) || coefficient_overflow(R)
        u
    end
end
function initial_coefficients!(u, y, R, D::Int)
    e = binade(R)
    m = shift(R, -e)
    for j in 0:(D - 1)
        u[j + 1] = shift(over_rising(y[j + 1].s[0] * m^j, 0, j), y[j + 1].e + j * e)
    end
    return u
end

# The function on numbers against the function on constant `Local` numbers: at the
# germ, at two points of the computed solution and at one off it. See `audit.jl`.
# There is no residual here. A branch of the function ends somewhere, and beyond
# that point the jet is right and the function on numbers is another one.
@noinline function audit_opaque(@nospecialize(problem::Problem), jets::Vector{Vector{T}}, c::T, u, scaled::Bool, R::S) where {T, S}
    N, D = components(problem), order(problem)
    p = Point{T, S}(c, shift(R, -binade(R)), binade(R))
    v = scaled ? T[from_scaled(u[j], D == 1 ? 0 : j - 1, p) for j in eachindex(u)] : T[x for x in u]
    points = Scatter(foldl(mix, map(digits_of, v); init = mix(digits_of(c), digits_of(R))))
    reach = audited_disc(jets, D, S)
    compare_opaque(problem, c, v)
    for i in 1:3
        t = reach * next!(points, S)
        x = states_at(jets, (N, D), t, p, length(jets[1]) - 1)
        i == 3 && (x = map(y -> y + y * next!(points, S) / 4, x))
        compare_opaque(problem, c + t * R, x)
    end
    return
end
function compare_opaque(@nospecialize(problem::Problem), z::T, x::Vector{T}) where {T}
    is_finite(z) && all(is_finite, x) || return
    values = values_at_germ(problem, z, x)
    isempty(values) && return
    constant_series(y) = normalised(Series([y, zero(T)]))
    seen = try
        first_order(problem, z, zero(scalartype(T)), map(constant_series, x), 2; partials = false)
    catch err
        err isa OutsideDomain ? (return) : rethrow()
    end
    for (a, y) in zip(seen[(end - length(values) + 1):end], values)
        agrees_with_numbers(a.value, y) ||
            throw(InconsistentRHS("at z = $z the right-hand side gives $y for numbers of type $T, but $(at_germ(a)) for series"))
    end
    return
end
