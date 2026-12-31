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
    problem = ws.problem
    return shaped(problem, newton_jets(problem, ws.order, convert(T, centre), state, convert(scalartype(T), scale)))
end
@noinline function newton_jets(@nospecialize(problem::Problem{N, D}), order::Int, c::T, state, R) where {N, D, T}
    check_germ(c, R)
    y = initial_iterate(T, state, R, N * D, D > 1)
    goal = order + 2 - D # coefficients of u⁽ᴰ⁻¹⁾ that fix the jet
    m = 1
    while m < goal
        n = min(2m, goal - 1)
        y = newton_step(problem, c, R, y, n)
        m = n + 1
    end
    jets = assemble_jets(order, y, state, R, D) # first, as it reports coefficients out of range
    check_solution(problem, c, R, y)
    return jets
end

"The `M` components at order 0, in units of their own. `rising` if component `i` is `u⁽ⁱ⁻¹⁾`."
function initial_iterate(::Type{T}, state, R, M, rising) where {T}
    u = entries(state)
    length(u) == M || wrong_state(length(u), M)
    return map(1:M) do i
        v = convert(T, u[i])
        is_finite(v) || throw(ArgumentError("The initial value $v is not finite."))
        y = normalised(Series([v]))
        if state isa TaylorState && rising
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
    # Propagate units for identically-zero components through the Jacobian so μ[i] is never NO_BINADE when coupled.
    for _ in 1:M
        changed = false
        for i in 1:M
            μ[i] != NO_BINADE && continue
            e = NO_BINADE
            if !isempty(f[i].partials)
                for j in 1:M
                    if !is_nothing(f[i].partials[j]) && μ[j] != NO_BINADE
                        ej = size_of(multiply(ρ, f[i].partials[j]))
                        ej != NO_BINADE && (e = max(e, unit_add(ej, μ[j])))
                    end
                end
            end
            if e != NO_BINADE
                μ[i] = e
                changed = true
            end
        end
        changed || break
    end
    for i in 1:M
        μ[i] == NO_BINADE && (μ[i] = 0)
    end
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
        δ[i][k + 2] = s / (k + 1)
    end
    return [normalised(Series(pad_series(y[i], n + 1, μ[i]) + δ[i]), μ[i]) for i in 1:M]
end
size_of(a::Scaled) = all(iszero, a.s) ? NO_BINADE : a.e

"The first `n` coefficients in units of `2^μ`."
function pad_series(a::Scaled{T}, n, μ) where {T}
    return T[k <= order(a.s) ? shift(a.s[k], a.e - μ) : zero(T) for k in 0:(n - 1)]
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
    check_nearby_opaque(problem, c, R, y)
    return
end
# Also check plain-number vs Local evaluation at a nearby point, to catch
# type specialisations (e.g. on Float64) that agree at the germ itself.
function check_nearby_opaque(@nospecialize(problem::Problem), c::T, R, y::Vector{Scaled{T}}) where {T}
    S = scalartype(T)
    u0 = map(at_germ, y)
    all(is_finite, u0) || return
    step_z = (S <: AbstractFloat && abs(R) < S(1e-3)) ? one(S) : R
    for θ in (one(S) * 3 / 8, -one(S) * 5 / 16, one(S) / 16, -one(S) / 32)
        dz = θ * (θ == one(S) * 3 / 8 ? step_z : R)
        qc = c + dz
        qu = map(eachindex(u0)) do i
            u0[i] + shift(one(T) * θ / i, y[i].e == NO_BINADE ? 0 : y[i].e)
        end
        all(is_finite, qu) || continue
        plain_vals = values_at_germ(problem, qc, qu)
        isempty(plain_vals) && continue
        L = Local{T}
        local_vals = try
            vals = evaluate_rhs(problem, problem.rhs.f, L(qc), map(L, Tuple(qu)))
            map(v -> v isa Observed ? entered(v) : convert(L, v), vals)
        catch err
            err isa OutsideDomain ? continue : rethrow()
        end
        for l in eachindex(plain_vals)
            agrees_with_numbers(local_vals[l].value, plain_vals[l]) || throw(
                InconsistentRHS("at z = $qc the right-hand side gives $(plain_vals[l]) for numbers of type $T, but $(at_germ(local_vals[l])) for series")
            )
        end
        return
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

function assemble_jets(n::Int, y::Vector{Scaled{T}}, state, R, D::Int) where {T}
    S = scalartype(T)
    return map(1:(length(y) ÷ D)) do c
        u = Vector{T}(undef, n + 1)
        if D == 1
            u .= pad_series(y[c], n + 1, 0)
        else
            # u⁽ᴰ⁻¹⁾ determines the rest: U_k = R^{D-1} (y_D)_{k-D+1} / ((k-D+2)⋯k)
            initial_coefficients!(u, y, R, D)
            e = binade(R)
            m1 = shift(R, -e)
            pm, pe = one(S), 0
            for _ in 1:(D - 1)
                pm *= m1
                r = binade(pm)
                if r != 0 && r != NO_BINADE
                    pm = shift(pm, -r)
                    pe += r
                end
            end
            for k in D:n
                coeff = y[D].s[k - D + 1] * pm
                ek = y[D].e + (D - 1) * e + pe
                if S <: AbstractFloat
                    dm, de = one(S), 0
                    for l in (k - D + 2):k
                        dm *= l
                        r = binade(dm)
                        if r != 0 && r != NO_BINADE
                            dm = shift(dm, -r)
                            de += r
                        end
                    end
                    u[k + 1] = shift(coeff / dm, ek - de)
                else
                    denom = prod(big(l) for l in (k - D + 2):k)
                    u[k + 1] = shift(coeff / denom, ek)
                end
            end
        end
        all(is_finite, u) || throw(JetOverflow("a coefficient of the jet with scale $R is not representable"))
        u
    end
end
function initial_coefficients!(u, y, R, D::Int)
    S = scalartype(eltype(u))
    e = binade(R)
    m = shift(R, -e)
    fm, fe = one(S), 0
    for j in 0:(D - 1)
        if j > 0
            fm *= m
            fm /= j
            r = binade(fm)
            if r != 0 && r != NO_BINADE
                fm = shift(fm, -r)
                fe += r
            end
        end
        u[j + 1] = shift(y[j + 1].s[0] * fm, y[j + 1].e + j * e + fe)
    end
    return u
end
