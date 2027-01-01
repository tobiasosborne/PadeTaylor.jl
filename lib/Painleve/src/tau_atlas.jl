# τ as an atlas. The atlas of a solution u gives (log τ)′ = H(ζ, u, u′), which has simple poles with the residue 1, so τ is entire. Each chart
# of u becomes one of τ: a polynomial times the exponential of a quadratic one, which a pole of u does not disturb. It is only a simple zero of the polynomial.

export tau, logtau, hamiltonian, relative_error_at

"""
    TauSection

`τ(z) = exp(constant + g(s)) Σ c[k+1] s^k` with `s = (z - centre)/scale` and a polynomial `g` without a constant term, whose coefficients are `gauge`. Where the chart is among
poles, `g` is quadratic and only takes the growth of `τ` from the coefficients `c`. Where it is not, `c` is a product over the few zeros about and `g` is long. Next to a
fixed singularity that the coordinate does not open, `g` also has `m log(1 - s/p)` for each `(p, m)` in `branches`.
`drift` is the relative error that the solution itself brings in over the chart, and `offset` the error of `constant`.
"""
struct TauSection{T, C} <: PadeTaylor.Approximant
    centre::Complex{T}
    scale::T
    constant::C
    gauge::Vector{Complex{T}}
    branches::Vector{NTuple{2, Complex{T}}}
    c::Vector{Complex{T}}
    tail::T
    drift::T
    offset::T
end
function _gauge(a::TauSection, s)
    g = s * evalpoly(s, a.gauge)
    isempty(a.branches) && return g
    return g + sum(((p, m),) -> m * log(1 - s / p), a.branches)
end
function _gauge_slope(a::TauSection, s)
    g = zero(s)
    for k in length(a.gauge):-1:1
        g = muladd(g, s, k * a.gauge[k])
    end
    isempty(a.branches) && return g
    return g + sum(((p, m),) -> m / (s - p), a.branches)
end
_gauge_size(a::TauSection, r) = r * evalpoly(r, map(abs, a.gauge))
_local(a::TauSection{T}, z) where {T} = (Complex{T}(z) - a.centre) / a.scale
(a::TauSection)(z) = (s = _local(a, z); exp(_narrow(a.constant) + _gauge(a, s)) * evalpoly(s, a.c))
# P, and the numerator of (log τ)′, in units of the chart
function _tau_pair(a::TauSection, s)
    p, d = zero(s), zero(s)
    for k in length(a.c):-1:1
        d = muladd(d, s, p)
        p = muladd(p, s, a.c[k])
    end
    return p, d + _gauge_slope(a, s) * p
end
PadeTaylor.derivatives(a::TauSection, z, ::Val{1}) = (a(z),)
function PadeTaylor.derivatives(a::TauSection, z, ::Val{2})
    s = _local(a, z)
    p, d = _tau_pair(a, s)
    e = exp(_narrow(a.constant) + _gauge(a, s))
    return e * p, e * d / a.scale
end
# The errors of P and of the numerator at s, and the size of P about s: that of the sum of its terms
function _tau_errors(a::TauSection{T}, s) where {T}
    r, size, rise, turn = abs(s), zero(T), zero(T), zero(T)
    for k in length(a.c):-1:1
        c = abs(a.c[k])
        turn = muladd(turn, r, 2rise)
        rise = muladd(rise, r, size)
        size = muladd(size, r, c)
    end
    g, ε = abs(_gauge_slope(a, s)), 4eps(T)
    grown = _gauge_size(a, r)
    # An error of H is integrated over the chart, and moves a zero.
    p = (ε * (1 + grown) + a.tail) * size + a.drift * (size + rise) * r
    d = (ε + a.tail) * (length(a.c) + length(a.gauge)) * size + ε * (1 + grown) * (rise + g * size) + a.drift * (size + rise + (rise + turn) * r + g * (size + rise) * r)
    return p, d, size
end
struct TauError{A}
    section::A
end
function (e::TauError)(t)
    a = e.section
    p, _, size = _tau_errors(a, t)
    return exp(real(_narrow(a.constant) + _gauge(a, t))) * (p + a.offset * size)
end
const TauChart = Chart{<:PadeTaylor.Coordinate, <:TauSection}
# Two values of τ are compared in units of its size in the chart: it runs through all magnitudes, and beyond those of a Float64.
function PadeTaylor._distance(a::TauChart, b::TauChart, z, scale)
    x, y = a.approximant, b.approximant
    s, t = _local(x, z), _local(y, z)
    shift = exp(_narrow(x.constant - y.constant) + _gauge(x, s) - _gauge(y, t))
    return abs(shift * evalpoly(s, x.c) - evalpoly(t, y.c)) / _tau_errors(y, t)[3]
end
function PadeTaylor._defect(a::TauChart, b::TauChart, i, j, z)
    d = PadeTaylor._distance(a, b, z, 1)
    e = relative_error_at(a, z) + relative_error_at(b, z)
    return (; i, j, z, defect = d, error = e, matches = d <= e)
end
"""
    relative_error_at(chart, z)
    relative_error_at(T, z)

The error of `τ` in units of its size about `z`, which is that of the terms of the polynomial: it does not vanish with `τ`.
"""
function relative_error_at(c::TauChart, z)
    a = c.approximant
    p, _, size = _tau_errors(a, _local(a, z))
    return p / size + a.offset
end
relative_error_at(T::Atlas, z) = relative_error_at(T[owner(T, z)], z)

"""
    logtau(T, z)

`log τ(z)`, on some branch, where `τ` itself may be out of the range of the numbers.
"""
logtau(T::Atlas, z) = logtau(T[owner(T, z)], z)
function logtau(c::TauChart, z)
    a = c.approximant
    s = _local(a, z)
    return _narrow(a.constant) + _gauge(a, s) + log(evalpoly(s, a.c))
end
# The zeros: the poles of u that τ sees
function PadeTaylor._charted_zeros(c::TauChart, value)
    iszero(value) || throw(ArgumentError("An atlas of τ finds its zeros, no other values."))
    a = c.approximant
    T = typeof(a.scale)
    out = PadeTaylor.Feature{T}[]
    for s in PadeTaylor._simple_roots(a.c, length(a.c) - 1, eps(T) * 8)
        abs(s) <= 1.01 || continue
        p, d = _tau_pair(a, s)
        s -= p / d
        d = _tau_pair(a, s)[2]
        e = _tau_errors(a, s)[1] / abs(d)
        z = a.centre + a.scale * s
        lead = exp(_narrow(a.constant) + _gauge(a, s)) * d / a.scale
        e < 0.1 && push!(out, PadeTaylor.Feature{T}(z, 1, lead, zero(z), e * a.scale + eps(T) * abs(z), false, false, false, false, true))
    end
    return out
end

# --- Building ---------------------------------------------------------------

_narrow(x) = PadeTaylor._narrow(x)
_wide(x) = PadeTaylor._widen(x)
# The state of the solution at z in the widest numbers that the chart has
_wide_state(problem, c::PadeTaylor.PairChart, z) = (d = c.germ_domain; derivatives(only(d.models), z, d.order))
_wide_state(problem, c, z) = germ_at(problem, c, _narrow(z)).state
_has_state(c::PadeTaylor.PairChart) = true
_has_state(c::PadeTaylor.SeriesChart) = c.domain isa Disc && !isnothing(c.germ_domain)
_has_state(c) = false

# Poles of u or points with another special value, in the chart and around it. Where they are only roughly known, they still take the worst of a
# pole outside the chart.
function _special_points(c::PadeTaylor.PairChart, values, reach, room)
    b = only(c.germ_domain.models)
    T = typeof(c.domain.radius)
    out = Complex{eltype(b.q) <: Complex ? typeof(real(b.q[1])) : eltype(b.q)}[]
    for v in values
        v isa Number || (append!(out, _moving_points(b, v, c.domain.radius, room)); continue)
        a = isinf(v) ? b : PadeTaylor._inverted(b, v)
        q = PadeTaylor._rough_vector(a.q)
        for s in PadeTaylor._simple_roots(q, a.n, eps(Float64) * 8)
            abs(s) * b.scale <= reach || continue
            s = convert(complex(eltype(a.q)), s)
            for _ in 1:3
                x = PadeTaylor._horner(a.q, a.n, s, Val(2))
                iszero(x[2]) && break
                step = x[1] / x[2]
                abs(step) < abs(s) / 100 || break
                s -= step
            end
            push!(out, b.centre + b.scale * s)
        end
    end
    return out
end
# Points where u takes the value v(z), a function. In the chart only, or close to it
function _moving_points(b, v, r, room)
    Z = complex(eltype(b.q))
    out = Z[]
    at(s) = convert(Z, v(b.centre + b.scale * s))
    inside(s) = room(ComplexF64(b.centre + b.scale * s)) > 0
    gap(s) = PadeTaylor._horner(b.p, b.m, s, Val(1))[1] - at(s) * PadeTaylor._horner(b.q, b.n, s, Val(1))[1]
    M, ρ = 64, 0.9Float64(r / b.scale)
    all(k -> inside(Z(ρ * cispi(2k / M))), 0:(M - 1)) || return out
    f = [ComplexF64(_narrow(gap(Z(ρ * cispi(2k / M))))) for k in 0:(M - 1)]
    all(isfinite, f) || return out
    a = [sum(j -> f[j + 1] * cispi(-2j * k / M), 0:(M - 1)) / M for k in 0:(M ÷ 2)]
    for s in PadeTaylor._simple_roots(a, length(a) - 1, 1e-12)
        abs(s) <= 1.3 || continue # in units of the circle
        slope = PadeTaylor._horner(a, length(a) - 1, s, Val(2))[2] / ρ
        x = Z(ρ * s)
        for _ in 1:4
            inside(x) || break
            step = gap(x) / slope
            abs(step) < 0.01ρ || break
            x -= step
        end
        push!(out, b.centre + b.scale * x)
    end
    return out
end
_special_points(c, values, reach, room) = Complex{typeof(_wide(c.domain.radius))}[]

function _tau_chart(problem, c, density, values, fixed, room)
    z₀, r = center(c), c.domain.radius
    T = typeof(r)
    W = typeof(_wide(r))
    Z = Complex{W}
    centre, R = Z(z₀), W(r)
    H(z) = Z(density(z, _wide_state(problem, c, z)))
    distance(p) = Float64(abs(p - centre)) / r
    singular = [Z(_wide(p)) for p in fixed(ComplexF64(z₀), 3Float64(r))]
    any(p -> distance(p) <= 1.001, singular) && return nothing # τ has a branch point there
    points = [singular; filter(p -> room(ComplexF64(p)) > 0.1r, _special_points(c, values, 3Float64(r), room))]
    # Two roots at the same place are one double point.
    for i in length(points):-1:2
        any(j -> Float64(abs(points[i] - points[j])) < 1e-3r, 1:(i - 1)) && deleteat!(points, i)
    end
    near(i) = minimum(j -> i == j ? Inf : Float64(abs(points[i] - points[j])), eachindex(points); init = Float64(r))
    poles, branches = Z[], Tuple{Z, Z}[]
    for (i, p) in enumerate(points)
        η = 0.25 * min(near(i), Float64(r), room(ComplexF64(p)))
        # Beyond the chart the pair is a poor solution. A residue that is not 1 there is none.
        m = sum(k -> (h = Z(η * cispi(k / 4)); H(p + h) * h), 0:7) / 8
        x = ComplexF64(_narrow(m))
        if i <= length(singular)
            distance(p) < 1.6 && push!(branches, (p, m))
        elseif abs(x - 1) < 0.05
            push!(poles, p)
        elseif abs(x) > 0.05 && distance(p) <= 1.02
            error("The density has the residue $x at $(ComplexF64(_narrow(p))), not 0 or 1.")
        end
    end
    drift = _tau_drift(problem, c, density, T)
    small = Float64(eps(T))
    regular(z) = H(z) - sum(p -> inv(z - p), poles; init = zero(Z)) - sum(((p, m),) -> m / (z - p), branches; init = zero(Z))
    section(gauge, c, tail) = TauSection{T, Z}(Complex{T}(z₀), T(r), zero(Z), Complex{T}.(_narrow.(gauge)),
        [(Complex{T}(_narrow((p - centre) / R)), Complex{T}(_narrow(m))) for (p, m) in branches], Complex{T}.(_narrow.(c)), T(tail), drift, zero(T))
    # The density without its poles, on a circle away from them. Far in, little of the error of the pair is there, but what there is grows on the way out.
    clear(ρ) = minimum(p -> abs(distance(p) - ρ), points; init = 1.0)
    edge = _tau_edge(c, density, T)
    best = nothing
    for ρ in sort([0.7, 0.65, 0.75, 0.6, 0.8, 0.9, 1.0]; by = ρ -> -min(clear(ρ), 0.1) + (ρ > 0.8))
        clear(ρ) > 0.02 || continue
        a = _tau_fit(regular, section, poles, centre, R, ρ, small)
        (isnothing(best) || a.tail < best.tail) && (best = a)
        best.tail < max(16small, edge) && break
    end
    return _with_tail(best, best.tail + edge)
end
function _tau_fit(regular, section, poles, centre::Z, R::W, ρ, small) where {W, Z}
    M, most = 64, W <: BigFloat ? 1024 : 256
    while true
        unit = [Z(cispi(W(2k) / M)) for k in 0:(M - 1)]
        fourier(f) = circshift(_fourier(f, unit, 1), M ÷ 2) ./ M # from the power -M/2 on
        f = [R * ρ * regular(centre + R * ρ * u) for u in unit]
        # Laurent coefficients of the regular part on the circle. All in units of the circle
        a = fourier(f)
        at(k) = a[k + M ÷ 2 + 1]
        top = maximum(k -> Float64(abs(at(k))), (M ÷ 2 - 4):(M ÷ 2 - 1))
        top > small * 1e-5 * (1 + maximum(x -> Float64(abs(x)), f)) && M < most && (M *= 2; continue)
        roots = [(p - centre) / (R * ρ) for p in poles]
        # First the long exponent and the product over the zeros
        b = [at(k) / (k + 1) for k in 0:(M ÷ 2 - 1)]
        noise = maximum(k -> Float64(abs(at(k)) / max(1, -k - 1)), (-M ÷ 2):-1)
        gauge, tail = _cut(b, 1, noise, ρ, 1.0, small)
        product = [one(Z)]
        for x in roots
            size = max(one(W), abs(x))
            product = ([zero(Z); product .* W(ρ)^-1] .- [product .* x; zero(Z)]) ./ size
        end
        tail < 16small && return section(gauge, product, tail)
        # Then the quadratic exponent and the entire function that remains. At the centre it is 1, unless that is next to a zero.
        rest(u) = sum(k -> k in (-1, 0, 1) ? zero(Z) : at(k) * u^(k + 1) / (k + 1), (-M ÷ 2):(M ÷ 2 - 1))
        b = fourier([exp(rest(u)) * prod(x -> (u - x) / max(1, abs(x)), roots; init = one(Z)) for u in unit])
        # The coefficients of its negative powers are noise, and the others have as much.
        noise = maximum(k -> Float64(abs(b[k])), 1:(M ÷ 2))
        total = Float64(maximum(k -> abs(b[M ÷ 2 + k]) / ρ^(k - 1), 1:8))
        all(isfinite, _narrow.(b)) && isfinite(total) || return section(gauge, product, tail)
        entire, other = _cut(b[(M ÷ 2 + 1):end], 0, noise, ρ, total, small)
        # Too few coefficients to end with
        min(tail, other) > 16small && max(length(entire), length(gauge)) > M ÷ 2 - 14 && M < most && (M *= 2; continue)
        other < tail && return section([at(0) / ρ, at(1) / (2W(ρ)^2)], entire ./ W(total), other)
        return section(gauge, product, tail)
    end
end
# Σⱼ f[j+1] conj(unit[step j k + 1]) for a length that is a power of two
function _fourier(f, unit, step)
    n = length(f)
    n == 1 && return f
    a, b = _fourier(f[1:2:end], unit, 2step), _fourier(f[2:2:end], unit, 2step)
    t = [conj(unit[step * (k - 1) + 1]) * b[k] for k in 1:(n ÷ 2)]
    return [a .+ t; a .- t]
end
# Coefficients on the circle of radius ρ, from the power `first` on, in units of the chart and up to where they are negligible. The true ones fall until the error of
# the pair itself shows, which grows, and the noise grows from the start. So stop where the rest is least. Returns the coefficients and a bound for the rest over `total`.
function _cut(b, first, noise, ρ, total, small)
    grown = [x / oftype(real(x), ρ)^(k + first - 1) for (k, x) in enumerate(b)]
    sizes = [Float64(abs(x)) / total for x in grown]
    # The next eight, and the rest as a geometric series
    beyond = map(1:(length(b) - 8)) do k
        x, y = sum(@view sizes[(k + 1):(k + 4)]), sum(@view sizes[(k + 5):(k + 8)])
        2x / (1 - min(y / max(x, floatmin(Float64)), 0.95)) + noise * ρ^-(k + first) / (1 - ρ) / total
    end
    n = something(findfirst(<(small / 4), beyond), argmin(beyond))
    return grown[1:n], beyond[n]
end
# What the chart's own truncation does to log τ out to its edge. It is not seen in the coefficients, since it is as analytic as the solution.
_tau_edge(c, density, ::Type{T}) where {T} = zero(T)
function _tau_edge(c::PadeTaylor.PairChart, density, ::Type{T}) where {T}
    d, r = c.germ_domain, c.domain.radius
    b, p = only(d.models), only(d.profiles)
    moves = map(0:15) do k
        z = center(c) + r * cispi(T(2k + 1) / 16)
        e = PadeTaylor.state_errors(p, PadeTaylor._localparameter(p, z), d.order)[1]
        _density_move(density, _wide(z), derivatives(b, _wide(z), d.order), e)
    end
    return T(sort!(moves)[8] * Float64(r) * 3 / (b.m + b.n + 1))
end
# The change of the density with that of the state, to first order
function _density_move(density, z, u, e)
    base = density(z, u)
    return sum(1:2) do i
        x = Float64(abs(e[i]))
        iszero(x) && return 0.0
        h = 1e-12 * max(Float64(abs(u[i])), 1e-3)
        Float64(abs(density(z, ntuple(j -> j == i ? u[j] + h : u[j], 2)) - base)) / h * x
    end
end
# What the error of the solution does to log τ over the chart: the change of H at the centre, and that of the places of the poles
function _tau_drift(problem, c, density, ::Type{T}) where {T}
    z = center(c)
    g = z in c.germ_domain ? germ_at(problem, c, z) : return T(1e-10)
    u = map(_wide, Tuple(g.state))
    L = PadeTaylor._error_factor(g.error, 2)
    base = density(_wide(z), u)
    d = 0.0
    for j in axes(L, 2)
        size = maximum(i -> Float64(abs(L[i, j])), 1:2)
        iszero(size) && continue
        h = 1e-12 / size
        v = ntuple(i -> u[i] + _wide(L[i, j]) * h, 2)
        d = hypot(d, Float64(abs(density(_wide(z), v) - base)) / h)
    end
    moved = maximum(p -> Float64(p.error), PadeTaylor._contained(PadeTaylor._charted_poles(c), c); init = 0.0)
    return T(3d * Float64(c.domain.radius) + moved / Float64(c.domain.radius))
end

"""
    tau(A; at=nothing)
    tau(A, density, values; at=nothing)

An atlas of the `τ` function of the solution in the atlas `A`: `(log τ)′ = H`, Okamoto's Hamiltonian along the solution (see [`density`](@ref)), with
`τ(at) = 1`. Without `at` the constant is that of some chart. `τ` is entire for P I, P II and P IV, and in the coordinate of the atlas for P III, P V and P VI.

    T = tau(A)
    T(z), logtau(T, z)        # τ, and its logarithm where τ leaves the range of the numbers
    hamiltonian(T)            # (log τ)′ as an atlas, with the zeros of τ as its poles
    zeros(T), defects(T)

Each chart of `A` becomes one chart of `T`. Charts that are no discs, those out to infinity, are left out. The second form integrates any `density(z, (u, u′))` all of whose
poles are simple with the residue 1, or removable. They have to be among the points where `u` has one of the `values`, which are numbers or functions of `z`.

`tau(S)` for a surface of Painlevé VI gives the atlases of all sheets as a `Dict`, with `τ` continued from sheet to sheet.
"""
function tau(A::Atlas; equation = _equation_of(A), kwargs...)
    e = equation
    r = Roots(e)
    return tau(A, (z, s) -> density(r, z, s), _tau_values(r); fixed = (z, reach) -> _fixed_points(r.coordinate, r, z, reach),
        room = r.coordinate isa Modular ? imag : z -> Inf, kwargs...)
end
function _equation_of(A::Atlas)
    f = A.problem isa ODE && hasproperty(A.problem.rhs, :f) ? A.problem.rhs.f : nothing
    f isa Equation || throw(ArgumentError("The atlas is not one of a Painlevé equation. Give a density."))
    return f
end
"The values of `u` at the zeros of `τ`: numbers, or functions of the position. For P VI it is `z`."
_tau_values(::Union{Roots{:I}, Roots{:II}, Roots{:IV}}) = (Inf,)
_tau_values(r::Roots{:VI}) = (ζ -> position(r.coordinate, ζ),)
_tau_values(::Union{Roots{:III}, Roots{:IIID7}}) = (0,)
_tau_values(::Roots{:IIID8}) = (0, Inf)
_tau_values(::Roots{:V}) = (1,)

# The fixed singularities that a coordinate leaves, within reach of a point of it
_fixed_points(c, r, z, reach) = ComplexF64[]
_fixed_points(::Direct, r::Euler, z, reach) = filter(p -> abs(p - z) <= reach, ComplexF64[0])
_fixed_points(::Direct, r::Roots{:VI}, z, reach) = filter(p -> abs(p - z) <= reach, ComplexF64[0, 1])
_around(z, reach, first) = filter(p -> abs(p - z) <= reach, [complex(0.0, first + 2π * k) for k in round(Int, (imag(z) - first) / 2π) .+ (-2:2)])
_fixed_points(::Exponential, r::Roots{:VI}, z, reach) = _around(z, reach, 0.0)
_fixed_points(::Logistic, r::Roots{:VI}, z, reach) = _around(z, reach, Float64(π))

function tau(A::Atlas, density, values; at = nothing, fixed = (z, reach) -> ComplexF64[], room = z -> Inf, tasks::Integer = Threads.nthreads())
    numbers = filter(i -> _has_state(A[i]), 1:length(A))
    isempty(numbers) && throw(ArgumentError("The atlas has no discs."))
    made = PadeTaylor._in_tasks(numbers, 1:tasks; chunk = 4) do i, _
        _tau_chart(A.problem, A[i], density, values, fixed, room)
    end
    kept = findall(!isnothing, made)
    numbers = numbers[kept]
    sections = Dict(i => something(a) for (i, a) in zip(numbers, made[kept]))
    first_chart = isnothing(at) ? first(numbers) : begin
        k = filter(i -> at in A[i], numbers)
        isempty(k) && throw(DomainError(at, "No disc of the atlas contains the point."))
        argmin(i -> relative_error(sections[i], at), k)
    end
    _join_constants!(sections, A, first_chart, at)
    T = typeof(sections[first_chart].scale)
    B = Atlas(nothing; tol = A.tol, germ_tol = A.germ_tol, scale = A.scale, T)
    for i in filter(i -> haskey(sections, i), numbers)
        c, a = A[i], sections[i]
        glue!(B, Chart(PadeTaylor.Affine(a.centre, a.scale), a; domain = c.domain, germ_domain = nothing, profile = TauError(a), sheet = c.sheet,
            provenance = (; source = i)); check = false)
    end
    return B
end

_with_constant(a::TauSection{T, C}, constant, offset) where {T, C} =
    TauSection{T, C}(a.centre, a.scale, constant, a.gauge, a.branches, a.c, a.tail, a.drift, offset)
_with_tail(a::TauSection{T, C}, tail) where {T, C} =
    TauSection{T, C}(a.centre, a.scale, a.constant, a.gauge, a.branches, a.c, tail, a.drift, a.offset)
# From chart to chart outwards, always on from the chart whose constant is known best
function _join_constants!(sections, A, first_chart, at)
    a = sections[first_chart]
    isnothing(at) || (a = _with_constant(a, -_exact_log(a, at), a.offset + relative_error(a, at)))
    sections[first_chart] = a
    done, queue = Set((first_chart,)), [first_chart]
    while !isempty(queue)
        k = argmin([sections[i].offset for i in queue])
        i = queue[k]
        deleteat!(queue, k)
        for j in PadeTaylor._neighbours(A, A[i])
            (j in done || !haskey(sections, j) || A[j].sheet != A[i].sheet) && continue
            z = PadeTaylor._witness(A[i], A[j])
            isnothing(z) && continue
            a, b = sections[i], sections[j]
            # A zero of τ near the witness costs digits. Try points around it.
            step = (abs(a.centre - b.centre) > 0 ? im * (b.centre - a.centre) / abs(b.centre - a.centre) : one(z)) * min(a.scale, b.scale) / 8
            zs = filter(w -> w in A[i] && w in A[j], [z + k * step for k in -2:2])
            isempty(zs) && continue
            w = argmin(w -> relative_error(a, w) + relative_error(b, w), zs)
            sections[j] = _with_constant(b, a.constant + _exact_log(a, w) - _exact_log(b, w), a.offset + relative_error(a, w) + relative_error(b, w))
            push!(done, j)
            push!(queue, j)
        end
    end
    filter!(p -> first(p) in done, sections)
    return sections
end
# The logarithm without the constant, and its error
_exact_log(a::TauSection, z) = (s = _local(a, z); _gauge(a, s) + log(evalpoly(s, a.c)))
function relative_error(a::TauSection, z)
    s = _local(a, z)
    return _tau_errors(a, s)[1] / abs(evalpoly(s, a.c))
end

# --- The Hamiltonian ---------------------------------------------------------

struct HamiltonianSection{A} <: PadeTaylor.Approximant
    tau::A
end
function PadeTaylor.homogeneous(a::HamiltonianSection, z)
    p, d = _tau_pair(a.tau, _local(a.tau, z))
    return d / a.tau.scale, p
end
(a::HamiltonianSection)(z) = /(homogeneous(a, z)...)
struct HamiltonianError{A, T}
    tau::A
    scale::T # of the values, as for a Padé chart
end
PadeTaylor.value_scale(e::HamiltonianError) = e.scale
function _wedge(e::HamiltonianError, t)
    p, d = _tau_pair(e.tau, t)
    δp, δd, _ = _tau_errors(e.tau, t)
    return d / e.tau.scale, p, (δd * abs(p) + δp * abs(d)) / e.tau.scale
end
(e::HamiltonianError)(t) = ((u, v, w) = _wedge(e, t); w * e.scale / (abs2(u) + abs2(e.scale * v)))
PadeTaylor.absolute_error(e::HamiltonianError, t) = ((_, v, w) = _wedge(e, t); w / abs2(v))
PadeTaylor._chordal_error(e::HamiltonianError, t, s, u) = HamiltonianError(e.tau, s)(t)

"""
    hamiltonian(T)

The atlas of `(log τ)′` from an atlas of [`tau`](@ref): Okamoto's Hamiltonian along the solution. It is read on the sphere like a solution, and has the residue 1 at all of its poles.
"""
function hamiltonian(T::Atlas)
    return PadeTaylor._transform(c -> Chart(c.coordinate, HamiltonianSection(c.approximant), HamiltonianError(c.approximant, one(c.approximant.scale)), nothing,
        (; source = c), c.sheet, c.domain, nothing), T, nothing)
end
PadeTaylor._charted_poles(c::Chart{<:PadeTaylor.Coordinate, <:HamiltonianSection}) =
    map(f -> typeof(f)(f.location, 1, one(f.leading), one(f.leading), f.error, false, false, false, false, true), PadeTaylor._charted_zeros(c.provenance.source, 0))

# --- Painlevé VI with its sheets -----------------------------------------------

"""
    tau(S::PVISurface)
    tau(S::PVIBranches)

The atlases of `τ` on all sheets, in the modular coordinate, by the words of the sheets. `τ` is 1 at some point of the first sheet and is continued from there over the sides of the sheets. On
algebraic solutions `τ` has in general more branches than `u`, since a turn may multiply it by a constant.
"""
tau(S::PVIBranches; kwargs...) = tau(S.surface; kwargs...)
function tau(S::PVISurface; kwargs...)
    out = Dict{SheetWord, Any}()
    for w in sort!(collect(keys(S.sheets)); by = w -> length(w.letters))
        T = tau(S.sheets[w]; S.equation, kwargs...)
        if !isempty(w.letters)
            k, A = last(w.letters), out[SheetWord(w.letters[1:(end - 1)])]
            best = nothing
            for s in _side(k, S.height)
                t = ComplexF64(turn(Modular(), big(s), (k,)))
                x = oftype(center(first(T)), s)
                (x in T && t in A) || continue
                a, b = A[owner(A, t)].approximant, T[owner(T, x)].approximant
                # The point t is rounded, which moves log τ by as much.
                e = relative_error(a, t) + a.offset + relative_error(b, x) + b.offset + 1e-16 * abs(_gauge_slope(a, _local(a, t))) / a.scale
                isnothing(best) || e < best[1] || continue
                best = (e, a.constant + _exact_log(a, t) - b.constant - _exact_log(b, x))
            end
            isnothing(best) && error("τ cannot be continued to the sheet $(w.letters).")
            T = _shifted(T, best[2], best[1])
        end
        out[w] = T
    end
    return out
end
# τ times exp(shift)
function _shifted(T::Atlas, shift, error)
    return PadeTaylor._transform(T, nothing) do c
        a = c.approximant
        b = _with_constant(a, a.constant + shift, a.offset + oftype(a.offset, error))
        Chart(c.coordinate, b; domain = c.domain, germ_domain = nothing, profile = TauError(b), sheet = c.sheet, provenance = c.provenance)
    end
end

# --- Tracy and Widom --------------------------------------------------------------

"""
    tracy_widom(β=2; region=Box(-10.0, 6.0, -2.0, 2.0), T=Float64, kwargs...)

The distribution function of Tracy and Widom for the largest eigenvalue of a random matrix, `β = 1` (real symmetric) or `2` (Hermitian), as an atlas: an entire function, read by `F(x)`, with its complex zeros `zeros(F)` and its
logarithmic derivative `hamiltonian(F)`. It is the `τ` function of the solution `q` of Hastings and McLeod, from

    (log F₂)′ = q′² - x q² - q⁴,     (log F₁)′ = (q + (log F₂)′)/2,     F(+∞) = 1.

`exp(-x³/24) F₁(x)` is Okamoto's `τ` of `-q`. For `β = 4` use `F₄ = (F₁ + F₂/F₁)/2`, whose argument some authors scale by `√2`.

    F = tracy_widom(2)
    F(-2.0)               # 0.4132241425
"""
function tracy_widom(β::Integer = 2; T::Type = Float64, region = Box(T(-10), T(6), T(-2), T(2)), kwargs...)
    β in (1, 2) || throw(ArgumentError("β is 1 or 2. F₄ = (F₁ + F₂/F₁)/2."))
    A = hastings_mcleod(; T, kwargs...)
    # Out to where q is below the precision, so that F is 1 there
    far = T((-1.5log(Float64(eps(T))))^(2 / 3) + 1)
    cover!(A, region; maxcharts = 10^5)
    cover!(A, Box(min(region.x1, T(0)), far, T(-0.25), T(0.25)); maxcharts = 10^5)
    energy(x, (q, v)) = v^2 - q^2 * (x + q^2)
    density = β == 2 ? energy : (x, s) -> (s[1] + energy(x, s)) / 2
    return tau(A, density, (Inf,); at = complex(far))
end

tau(u::Transcendent, args...; kwargs...) = tau(atlas(u), args...; kwargs...)
_equation_of(u::Transcendent) = _equation_of(atlas(u))
equation(A::Union{Atlas, Transcendent}) = _equation_of(A)
