# What a user holds: a solution by its name, which answers at any argument.

export Transcendent, painleve, atlas, value_and_error

"""
    Transcendent

A Painlevé transcendent as a function: `u(x)` at any real or complex point. The functions of [`named_solutions`](@ref) return one, and [`painleve`](@ref) makes one from initial data.

    u = hastings_mcleod()
    u(-3.2)                  # a real number at a real point
    u'(-3.2)                 # the derivative
    u.(-5:0.01:5)            # or read(u, xs), in several tasks
    value_and_error(u, 2.0)  # with the stated error
    u(1 + 2im)

On the real line it is read from a table of short pieces, each with its error, and from the asymptotic laws at the ends. Everywhere else, and for everything else one asks, there is an
atlas, [`atlas(u)`](@ref), which grows when a point is asked for that it does not cover. `cover!`, `poles`, `zeros`, `tau`, `defects`, `compare` and `map` take a `Transcendent` where they take an `Atlas`.
A `Transcendent` can be read and can grow from several tasks at once.

Where the solution cannot be reached, a [`OutOfReach`](@ref) says how far it got and why.
"""
mutable struct Transcendent{T <: Real, S <: Union{T, Complex{T}}} # S is the type of a value at a real point
    const name::String
    const build::Any                # () -> Atlas
    const ends::Any                 # the tails (left, right) and what is known between them, see `_line`
    const coordinate::Coordinate
    @atomic atlas::Union{Nothing, Atlas}
    @atomic line::RealLine{T}
    const key::String
    const lock::ReentrantLock
    const memo::Dict{Symbol, Any}
end

"""
    OutOfReach(name, z, reason)

Thrown where a [`Transcendent`](@ref) cannot give a value: with the reason, and how far it got.
"""
struct OutOfReach <: Exception
    name::String
    z::Any
    reason::String
end
Base.showerror(io::IO, e::OutOfReach) = print(io, "OutOfReach: ", e.name, " at ", e.z, ": ", e.reason)

"""
    Ends(; left, right, better, law)

What the atlas of a solution does not know by itself: the [`Tail`](@ref)s of the real line, or functions that make them from the [`Transcendent`](@ref); `better() -> [(a, b, states, poles), …]`, in increasing
order, parts of the line with states that are more accurate than the atlas; and `law(z, turns) -> (u, u′, δu, δu′)` at complex points, or `nothing` where it does not hold.
"""
Base.@kwdef struct Ends
    left::Any = nothing
    right::Any = nothing
    better::Any = nothing
    law::Any = nothing
end

function Transcendent{T}(build, name::AbstractString; ends = Ends(), coordinate::Coordinate = Direct(), isreal::Bool = true, at = nothing, key::AbstractString = "") where {T}
    u = Transcendent{T, isreal ? T : Complex{T}}(String(name), build, ends, coordinate, nothing, RealLine{T}(), String(key), ReentrantLock(), Dict{Symbol, Any}())
    isnothing(at) || (u.memo[:at] = at)
    return u
end
"On the real line, between the fixed singularities about the point where the solution is given"
Base.isreal(::Transcendent{T, S}) where {T, S} = S === T
"""
    Transcendent(A::Atlas, name="u"; real=true)

The solution in an atlas as a function that grows. With `real`, it is taken to be real on the real line.
"""
function Transcendent(A::Atlas, name::AbstractString = "u"; real::Bool = false)
    T = typeof(float(A.tol))
    u = Transcendent{T}(() -> A, name; coordinate = _outer(_coordinate_of(A)), isreal = real)
    return u
end
_coordinate_of(A::Atlas) = A.problem isa ODE && hasproperty(A.problem.rhs, :f) && A.problem.rhs.f isa Equation ? coordinate(A.problem.rhs.f) : Direct()
# The named solutions of P I are written in the variable of their atlas.
_outer(c::Coordinate) = c isa Reflected ? Direct() : c
Base.show(io::IO, u::Transcendent) = print(io, u.name)
function Base.show(io::IO, ::MIME"text/plain", u::Transcendent{T}) where {T}
    A, l = u.atlas, u.line
    print(io, u.name, ", a Painlevé transcendent", isreal(u) ? ", real on the real line" : "")
    T === Float64 || print(io, ", in ", T)
    isempty(l) || print(io, "\n  table of ", length(l.pieces), " pieces on [", round(Float64(first(l.edges)); sigdigits = 4), ", ", round(Float64(last(l.edges)); sigdigits = 4), "]",
        l.left isa NoTail ? "" : ", a law to the left", l.right isa NoTail ? "" : ", a law to the right")
    isnothing(A) || print(io, "\n  atlas of ", length(A), " charts")
end
Base.broadcastable(u::Transcendent) = Ref(u)

"""
    atlas(u::Transcendent)

The [`Atlas`](@ref) behind `u` as it is now. It is built at the first call and grows with `u`.
"""
function atlas(u::Transcendent)
    haskey(u.memo, :moved) && return atlas(u.memo[:moved][1])
    A = @atomic u.atlas
    isnothing(A) || return A
    return lock(u.lock) do
        A = @atomic u.atlas
        isnothing(A) || return A
        A = _stored_atlas(u.build, u)
        @atomic u.atlas = A
        return A
    end
end
atlas(A::Atlas) = A

# The charts are shared, and the containers are new. So a copy can grow while others read the original.
_fork(A::Atlas{P, M, C, T, D, V}) where {P, M, C, T, D, V} = foldl((B, c) -> glue!(B, c; check = false), A.charts;
    init = Atlas{P, M, C, T, D, V}(A.problem, A.maker, empty(A.charts), PadeTaylor.DiscIndex{D}(), Int[], Int[], A.tol, A.germ_tol, A.scale))

const REACH_CHARTS = 4000 # about half a minute
"""
    cover!(u::Transcendent, target; kwargs...)

Grow the atlas of `u` over a region, as for an [`Atlas`](@ref). Returns the report.
"""
function PadeTaylor.cover!(u::Transcendent, target; maxcharts = REACH_CHARTS, kwargs...)
    haskey(u.memo, :moved) && return cover!(u.memo[:moved][1], target; maxcharts, kwargs...)
    return lock(u.lock) do
        B = _fork(atlas(u))
        if haskey(u.memo, :source)
            # An image grows with its source, which may know a law where the image does not.
            Φ, v = u.memo[:source]
            cover!(v, target; maxcharts, kwargs...)
            n = length(atlas(v))
            get(u.memo, :mapped, 0) == n || (B = map(Φ, atlas(v)); u.memo[:mapped] = n)
        end
        report = cover!(B, target; maxcharts, kwargs...)
        @atomic u.atlas = B
        return report
    end
end
function _reach!(u::Transcendent{T}, ζ, z) where {T}
    return lock(u.lock) do
        A = atlas(u)
        ζ in A && return A
        # Charts do not get larger on the way out into a field of poles.
        discs = [Float64(c.domain.radius) for c in A if c isa PadeTaylor.PairChart]
        near = minimum(c -> Float64(abs(center(c) - ζ)), (c for c in A if c.domain isa Disc); init = Inf)
        isempty(discs) || near < 2REACH_CHARTS * maximum(discs) || throw(OutOfReach(u.name, z,
            "no law is known in this direction, and continuation would take more than $REACH_CHARTS charts. `cover!(u, region; maxcharts)` goes as far as you let it."))
        report = cover!(u, Point(Complex{T}(ζ)))
        A = atlas(u)
        ζ in A && return A
        far = argmin(c -> Float64(abs(center(c) - ζ)), [c for c in A if c.domain isa Disc])
        throw(OutOfReach(u.name, z, report.reason === :limit ? "continuation has used $REACH_CHARTS charts and is at $(ComplexF64(center(far)))." :
            "the accumulated error reaches the tolerance $(Float64(A.tol)) at $(ComplexF64(center(far))). Ask for a smaller `tol` or for `T = BigFloat`."))
    end
end

# --- Reads --------------------------------------------------------------------

_place(u::Transcendent{T}, z, turns) where {T} = (c = u.coordinate; c isa Direct ? Complex{T}(z) : Complex{T}(locate(c, complex(T(real(z)), T(imag(z))))) + (iszero(turns) ? 0 : 2T(π) * turns * im))
function _chart_at(u::Transcendent, z, turns)
    ζ = _place(u, z, turns)
    A = atlas(u)
    i = PadeTaylor.tryowner(A, ζ)
    isnothing(i) && (A = _reach!(u, ζ, z); i = PadeTaylor.tryowner(A, ζ))
    return A, A[i], ζ
end
function (u::Transcendent{T})(z::Complex; turns::Integer = 0) where {T}
    return _complex_state(u, z, turns)[1]
end
function (u::Transcendent{T, S})(x::Real; turns::Integer = 0) where {T, S}
    iszero(turns) || return _complex_state(u, x, turns)[1]
    return u(T(x))
end
@inline function (u::Transcendent{T, T})(x::T) where {T <: AbstractFloat}
    l = @atomic :monotonic u.line
    i = _piece(l, x)
    i == 0 || return @inbounds _value(l.pieces[i], x)
    return _slow(u, x)
end
(u::Transcendent{T, Complex{T}})(x::T) where {T <: AbstractFloat} = isnan(x) ? complex(x) : _complex_state(u, x, 0)[1]
@noinline _slow(u::Transcendent{T, T}, x::T) where {T} = isnan(x) ? x : _read(u, x)::T
# The value at a real point from the table, which is extended to it
_read(u, x) = _with_line(t -> _value(t, x), (l, i) -> i == 0 ? _untabulated(_value, u, x) : _value(l.pieces[i], x), u, x)
function _with_line(tail, piece, u::Transcendent{T}, x) where {T}
    while true
        l = @atomic u.line
        i = _piece(l, x)
        i == 0 || return piece(l, i)
        for t in (l.left, l.right)
            x in t || continue
            isinf(x) && t isa LawTail && isnan(t.limit) && throw(OutOfReach(u.name, x, "no limit of the solution is known there."))
            return tail(t)
        end
        T === Float64 || return piece(l, 0)
        _extend!(u, x) || throw(DomainError(x, "$(u.name) is real on ($(join(_interval(u, T), ", "))). Give a complex argument for its continuation beyond."))
    end
end
# In other precisions there is no table: the pieces would be too short. Only the tails are kept.
function _untabulated(f, u::Transcendent{T}, x) where {T}
    lo, hi = _interval(u, T)
    lo < x < hi || return nothing
    if isempty(u.line.bins)
        lock(u.lock) do
            isempty(u.line.bins) && @atomic u.line = RealLine{T}(T[], Piece{T}[], zero(T), zero(T), Int32[1], false, _tails(u)...)
        end
        return _with_line(t -> f(t, x), (l, i) -> _untabulated(f, u, x), u, x)
    end
    for (a, b, states, _) in _better(u)
        a <= x <= b && return f(LawTail{T}(T(a), T(b), states), x)
    end
    return f(LawTail{T}(x, x, y -> ((a, b, e) = _complex_state(u, y, 0); (real(a), real(b), e, e))), x)
end

"""
    derivatives(u::Transcendent, z, Val(2))
    u'(z)

The value and the derivative. `u'` is the derivative as a function.
"""
PadeTaylor.derivatives(u::Transcendent, z::Complex, ::Val{2}; turns::Integer = 0) = _complex_state(u, z, turns)[1:2]
function PadeTaylor.derivatives(u::Transcendent{T, S}, z::Real, ::Val{2}; turns::Integer = 0) where {T, S}
    S === T && iszero(turns) || return _complex_state(u, z, turns)[1:2]
    x = T(z)
    isnan(x) && return x, x
    return _with_line(t -> _state(t, x), (l, i) -> i == 0 ? _untabulated(_state, u, x) : _state(l.pieces[i], x), u, x)::Tuple{T, T}
end
# (u, u′, δu) from a law or a chart
function _complex_state(u::Transcendent{T}, z, turns) where {T}
    law = u.ends.law
    if !isnothing(law) && isfinite(z)
        s = law(z, turns)
        isnothing(s) || return Complex{T}(s[1]), Complex{T}(s[2]), T(s[3]) + eps(T) * T(abs(s[1]))
    end
    _, c, ζ = _chart_at(u, z, turns)
    a, b = derivatives(c, ζ, Val(2))
    e = T(error_at(c, ζ))
    abs(a) < T(Inf) && e < abs(a) || _at_pole(c, ζ) && return Complex{T}(T(Inf)), Complex{T}(T(Inf)), T(Inf)
    u.coordinate isa Direct && return Complex{T}(a), Complex{T}(b), e
    # log z is rounded.
    return Complex{T}(a), Complex{T}(b / speed(u.coordinate, position(u.coordinate, ζ))), e + 2eps(T) * max(one(T), abs(ζ)) * abs(b)
end
# Whether ζ is not told from a pole of the chart
_at_pole(c, ζ) = c isa PadeTaylor.PairChart && any(f -> abs(f.location - ζ) <= 4f.error + 2eps(typeof(f.error)) * (abs(ζ) + c.domain.radius), PadeTaylor._charted_poles(c))
struct DerivativeOf{U}
    of::U
end
Base.adjoint(u::Transcendent) = DerivativeOf(u)
Base.show(io::IO, d::DerivativeOf) = print(io, d.of, "'")
Base.broadcastable(d::DerivativeOf) = Ref(d)
@inline function (d::DerivativeOf{Transcendent{T, T}})(x::T) where {T <: AbstractFloat}
    l = @atomic :monotonic d.of.line
    i = _piece(l, x)
    i == 0 || return @inbounds _state(l.pieces[i], x)[2]
    return derivatives(d.of, x, Val(2))[2]
end
(d::DerivativeOf)(z::Number; kwargs...) = derivatives(d.of, z, Val(2); kwargs...)[2]

"""
    value_and_error(u, z)

The value `u(z)` and its stated absolute error. Next to a pole the error grows with the value. A point that is not told from a pole has the value `Inf`, whose sign
means nothing at a simple pole, and the error `Inf`.
"""
value_and_error(u::Transcendent, z::Complex; turns::Integer = 0) = _complex_state(u, z, turns)[[1, 3]]
@inline function value_and_error(u::Transcendent{T, T}, x::T) where {T <: AbstractFloat}
    l = @atomic :monotonic u.line
    i = _piece(l, x)
    i == 0 && return u(x), PadeTaylor.error_at(u, x)
    p = @inbounds l.pieces[i]
    return _value(p, x), _errors(p, x)[1]
end
value_and_error(u::Transcendent{T}, x::Real; turns::Integer = 0) where {T} = iszero(turns) && isreal(u) ? value_and_error(u, T(x)) : _complex_state(u, x, turns)[[1, 3]]
PadeTaylor.error_at(u::Transcendent, z::Complex; turns::Integer = 0) = _complex_state(u, z, turns)[3]
function PadeTaylor.error_at(u::Transcendent{T, S}, z::Real; turns::Integer = 0) where {T, S}
    S === T && iszero(turns) || return _complex_state(u, z, turns)[3]
    x = T(z)
    isnan(x) && return x
    return _with_line(t -> _errors(t, x)[1], (l, i) -> i == 0 ? _untabulated((t, x) -> _errors(t, x)[1], u, x) : _errors(l.pieces[i], x)[1], u, x)::T
end
function PadeTaylor.homogeneous(u::Transcendent, z::Number; turns::Integer = 0)
    _, c, ζ = _chart_at(u, z, turns)
    return homogeneous(c, ζ)
end
"""
    read(u::Transcendent, xs; tasks=Threads.nthreads())

`u.(xs)` in several tasks.
"""
function Base.read(u::Transcendent{T, S}, xs::AbstractArray{<:Number}; tasks::Integer = Threads.nthreads()) where {T, S}
    out = similar(xs, eltype(xs) <: Real ? S : Complex{T})
    isempty(xs) && return out
    # The table grows to both ends first.
    eltype(xs) <: Real && foreach(u, extrema(xs))
    _fill!(out, u, xs, tasks)
    return out
end
_at(::Transcendent{T}, x::Real) where {T} = T(x)
_at(::Transcendent, z::Complex) = z
function _fill!(out, u, xs, tasks)
    PadeTaylor._run_tasks((k, _) -> (@inbounds out[k] = u(_at(u, xs[k])); nothing), length(xs), 1:tasks, 4096)
    return
end

# The logarithm of a wide number
_wide_place(::Direct, x::Real) = x
_wide_place(::Direct, x::Complex) = x
function _wide_place(c::Coordinate, x::Real)
    0 < x && (c isa Exponential || x < 1) && return oftype(float(x), locate(c, big(x)))
    return oftype(complex(float(x)), locate(c, complex(big(x))))
end
_wide_place(c::Coordinate, x::Complex) = oftype(float(x), locate(c, big(x)))

# --- The table -------------------------------------------------------------------

# States on the real line from an atlas, in the wide numbers of its germs
struct States{W, A <: Atlas, C <: Coordinate}
    atlas::A
    coordinate::C
end
_states(A::Atlas, c::Coordinate) = States{typeof(PadeTaylor._widen(one(float(A.tol)))), typeof(A), typeof(c)}(A, c)
Base.getproperty(s::States{W}, f::Symbol) where {W} = f === :W ? W : getfield(s, f)
function (s::States{W})(y) where {W}
    A, c = s.atlas, s.coordinate
    x = W(y) # a chart rounds other numbers to T
    ζ = _wide_place(c, x)
    chart = A[owner(A, complex(_narrow(real(ζ)), _narrow(imag(ζ))))]
    g = germ_at(A.problem, chart, complex(ζ))
    L = PadeTaylor._error_factor(g.error, 2)
    u, v = Tuple(g.state)
    δu, δv = (sqrt(sum(abs2, @view L[i, :])) for i in 1:2)
    k = c isa Direct ? one(x) : speed(c, x)
    δu += abs(_narrow(imag(u)))
    # The point of a germ of a series is rounded to T.
    chart isa PadeTaylor.PairChart || _narrow(ζ) == ζ || (δu += eps(typeof(δu)) * abs(_narrow(x)) * abs(_narrow(v)))
    return real(u), real(v) / k, δu, δv / abs(_narrow(k))
end
function _line_poles(A::Atlas, coordinate, a, b, θ = 0.0)
    states = _states(A, coordinate)
    p, q = minmax(Float64.(real.(_wide_place.(Ref(coordinate), (a, b))))...)
    out = Tuple{BigFloat, Int}[]
    for c in A
        c isa PadeTaylor.PairChart || continue
        z, r = ComplexF64(center(c)), Float64(c.domain.radius)
        abs(imag(z) - θ) < r && p - 2r < real(z) < q + 2r || continue
        for f in PadeTaylor._charted_poles(c)
            f.error < 1e-4 && abs(imag(f.location) - θ) <= 4f.error + 1e-12 && f.location in c || continue
            x = big(real(f.location))
            unit = one(x)
            coordinate isa Direct || (x = real(position(coordinate, complex(x, big(θ)))); unit = abs(speed(coordinate, x)))
            any(y -> abs(y[1] - x) < 1e-7 * unit, out) && continue
            # Newton steps for the zero of u^(-1/m), in the wide numbers of the germs. At the distance δ the series of u leaves an error
            # of δ² (δ⁵ where m = 2), and that of the state one of η/δ, which the mean of both sides removes.
            m = f.multiplicity
            newton(y) = ((u, v) = states(y); y + m * big(u) / big(v))
            for δ in (m == 1 ? (1e-4, 1e-7, 2e-11, 2e-11) : (1e-4, 1e-4))
                x = (newton(x + δ * unit) + newton(x - δ * unit)) / 2
            end
            push!(out, (x, f.multiplicity))
        end
    end
    return out
end
# The part of the real line on which the solution is real: between the fixed singularities about the point where it is given
_interval(u::Transcendent, ::Type{T}) where {T} = _interval(u.coordinate, get(u.memo, :at, T(1 // 2)), T)
_interval(::Coordinate, x, ::Type{T}) where {T} = (T(-Inf), T(Inf))
_interval(::Exponential, x, ::Type{T}) where {T} = x > 0 ? (zero(T), T(Inf)) : (T(-Inf), zero(T))
_interval(::Logistic, x, ::Type{T}) where {T} = x < 0 ? (T(-Inf), zero(T)) : x < 1 ? (zero(T), one(T)) : (one(T), T(Inf))
# The atlas has a coordinate t + iθ there, with a constant θ.
_shift(u::Transcendent{T}) where {T} = (x = get(u.memo, :at, 0.5); u.coordinate isa Direct || 0 < x < 1 || x > 0 && u.coordinate isa Exponential ? zero(T) : T(imag(locate(u.coordinate, complex(x)))))

# The tails that the atlas itself knows: the series of its makers along the real axis
function _tail(A::Atlas, side, ::Type{T}) where {T}
    sources = A.maker isa PadeTaylor.Dispatch ? A.maker.sources : ()
    for m in sources
        m isa PadeTaylor.Asymptotic && !iszero(m.coefficients[1]) || continue
        ω = ComplexF64(m.direction)
        abs(ω - side) < 1e-12 || continue
        t = _algebraic_tail(m, side, T)
        isnothing(t) || return t
    end
    return NoTail{T}()
end
function _algebraic_tail(m::PadeTaylor.Asymptotic, side, ::Type{T}) where {T}
    unit = Float64(eps(T))
    reach(r) = PadeTaylor._boutroux(m, r * side).r > PadeTaylor._reach(m, 2unit, PadeTaylor._exponential(m, r * side))
    r = 1.0
    while !reach(r)
        r *= 1.1
        r < 1e6 || return nothing
    end
    n = PadeTaylor._truncation(m, PadeTaylor._boutroux(m, r * side).r)
    root = m.direction^(1 // m.q)
    c = [m.coefficients[k + 1] * root^(m.a - k * m.b) for k in 0:n]
    maximum(x -> abs(imag(x)), c) <= 1e-12 * abs(c[1]) + 1e-12 * maximum(abs, c) || return nothing
    keep = something(findlast(k -> abs(real(c[k])) * r^(-(k - 1) * m.b / m.q) > unit / 8 * abs(c[1]), eachindex(c)), 1)
    return AlgebraicTail{T}(T(r), side, m.q, m.a, m.b, T.(real.(c[1:keep])), T(8unit))
end

const LINE_STEP = 4 # how much farther than asked the table goes, at least
_better(u::Transcendent) = isnothing(u.ends.better) ? [] : lock(() -> get!(() -> u.ends.better(), u.memo, :better), u.lock)
function _tails(u::Transcendent{T}) where {T}
    return map(((u.ends.left, -1), (u.ends.right, 1))) do (e, side)
        e isa Tail && return e
        t = isnothing(e) ? (u.coordinate isa Direct ? _tail(atlas(u), side, T) : NoTail{T}()) : e(T)
        return isnothing(t) ? NoTail{T}() : t
    end
end
# The state at a real point, wide where the atlas or a law gives it wide
function _wide_read(u::Transcendent, x)
    u(x) # the table may have to grow
    l = u.line
    for t in (l.left, l.right)
        x in t || continue
        t isa LawTail && return t.states(x)
        # The same series as a chart of the atlas is wide.
        t isa AlgebraicTail && u.coordinate isa Direct && !haskey(u.memo, :moved) && complex(x) in atlas(u) && break
        return (_state(t, x)..., _errors(t, x)...)
    end
    for (a, b, states, _) in _better(u)
        a <= x <= b && return states(x)
    end
    cover!(u, Point(complex(_narrow(_wide_place(u.coordinate, x)))))
    return _states(atlas(u), u.coordinate)(x)
end
"Extend the table to `x`. `false` if `x` is where the solution is not real."
function _extend!(u::Transcendent{T}, x::T) where {T}
    lock(u.lock) do
        l = u.line
        known(l) = _piece(l, x) > 0 || x in l.left || x in l.right
        known(l) && return true
        if isempty(l)
            l = _stored_line(() -> _first_line(u), u)
            @atomic u.line = l
            known(l) && return true
        end
        lo, hi = _interval(u, T)
        lo < x < hi || isinf(x) && (x == lo || x == hi) || return false
        side = x > last(l.edges) ? 1 : -1
        if (side > 0 ? l.right : l.left) isa NoTail
            _find_waves!(u, x, side)
            l = u.line
            known(l) && return true
        end
        isinf(x) && throw(OutOfReach(u.name, x, "no limit of the solution is known there."))
        a, b = first(l.edges), last(l.edges)
        edges, pieces = copy(l.edges), copy(l.pieces)
        try
            if x > b
                c = _beyond(b, x, hi, 1)
                l.right isa NoTail || (c = min(c, _inner(l.right, 1)))
                _add!(edges, pieces, u, b, c, 1)
            else
                c = _beyond(a, x, lo, -1)
                l.left isa NoTail || (c = max(c, _inner(l.left, -1)))
                # From a on to the left, in the order of the line
                e, p = T[], Piece{T}[]
                _add!(e, p, u, c, a, -1)
                edges, pieces = [e; edges[2:end]], [p; pieces]
            end
        finally
            @atomic u.line = RealLine(edges, pieces, l.left, l.right)
        end
        _store_line(u)
        return true
    end
end
const WAVE_ORDER = 12
# Where the waves of an oscillatory end are read off: the phase is about 50 there, and 120 for P V, whose
# series needs more, so that the series reach the last digit of a Float64.
_contact(e::Equation{1}, side) = side < 0 ? 24.0 : Inf
_contact(e::Equation{2}, side) = side < 0 ? 18.0 : Inf
function _contact(e::Equation{3}, side)
    _, _, γ, δ = parameters(e)
    return γ < 0 < δ ? max(2.0, 25 / Float64(sqrt(sqrt(big(-γ) * δ)))) : Inf
end
_contact(e::Equation{4}, side) = 10.0
_contact(e::Equation{5}, side) = (δ = parameters(e)[4]; δ < 0 ? max(2.0, 120 / sqrt(-Float64(δ) / 2)) : Inf)
_contact(e, side) = Inf
"""
If a real solution without a known law at an end of the line oscillates there, its two amplitudes are read from the state at one point, or from its Stokes multipliers, and the line
gets the waves as its tail (`src/connection/waves.md`). This is tried once, when a point beyond is asked for.
"""
function _find_waves!(u::Transcendent{T}, x, side) where {T}
    tried = side > 0 ? :right_waves : :left_waves
    haskey(u.memo, tried) && return
    A = atlas(u)
    f = A.problem isa ODE && hasproperty(A.problem.rhs, :f) ? A.problem.rhs.f : nothing
    f isa Union{Equation{1}, Equation{2}, Equation{3}, Equation{4}, Equation{5}} && !(coordinate(f) isa Reflected) || return
    u.coordinate isa Exponential && (get(u.memo, :at, 1.0) > 0) != (side > 0) && return # towards zero
    e = Equation{_number(f)}(parameters(f))
    far = _contact(e, side)
    side * x > far || return
    u.memo[tried] = true
    tail = nothing
    # Larger waves take their law farther out. At an end with poles on the line there are no waves.
    for k in (1.0, 1.6, 2.5, 4.5, 8.0)
        y = side * T(k * far)
        side * x > k * far || (k > 1 && delete!(u.memo, tried); return)
        tail = try
            u(y)
            isempty(_line_poles(atlas(u), u.coordinate, minmax(y, T(0.6) * y)..., Float64(_shift(u)))) || return
            _waves(e, u, y, side)
        catch err
            err isa Union{DomainError, OutOfReach, ArgumentError, ErrorException, PadeTaylor.KernelFailure, PadeTaylor.NotCoveredError} || rethrow()
            nothing
        end
        isnothing(tail) || break
    end
    isnothing(tail) && return
    l = u.line
    @atomic u.line = side > 0 ? RealLine(l.edges, l.pieces, l.left, tail) : RealLine(l.edges, l.pieces, tail, l.right)
    return
end
# A state of the line as a germ in z
function _real_germ_at(u::Transcendent{T}, x) where {T}
    u(x) # the atlas may have to grow
    c = u.coordinate
    cover!(u, Point(Complex{T}(_narrow(_wide_place(c, x)))))
    a, b, δa, δb = _states(atlas(u), c)(x)
    return Germ(Complex{BigFloat}(big(x)), (Complex{BigFloat}(big(a)), Complex{BigFloat}(big(b))); error = (big(δa), big(δb)))
end
_line_waves(e::Equation{1}, g, side) = wave_stokes(e, g; order = WAVE_ORDER), NaN
_line_waves(e::Equation{2}, g, side) = wave_stokes(e, g; order = WAVE_ORDER), 0.0
function _line_waves(e::Equation{3}, g, side)
    γ, δ = parameters(e)[3:4]
    branch = real(g.state[1]) > 0 ? 0 : 2
    return piii_waves(e, g; branch, orientation = side, order = WAVE_ORDER), (1 - branch) * sqrt(sqrt(-δ / γ))
end
_line_waves(e::Equation{4}, g, side) = piv_waves(e, g; ray = side < 0 ? 0 : 2, order = WAVE_ORDER), NaN
_line_waves(e::Equation{5}, g, side) = pv_waves(e, g; orientation = side, order = WAVE_ORDER), -1.0
function _waves(e, u, x::T, side) where {T}
    g = _real_germ_at(u, x)
    m, limit = @with ESTIMATED => true begin
        w, limit = _line_waves(e, g, side)
        WaveTail(e, w; order = WAVE_ORDER), limit
    end
    # The charts of a table have errors of some eps as well, and waves decay slowly. So do not wait for the last bit.
    return _wave_law(z -> (@with ESTIMATED => true germ_at(m, z)), side, T, T(limit); from = abs(Float64(x)), enough = 16eps(T))
end

# Where the table ends next. Towards a singular point it goes on in steps of a ratio.
function _beyond(edge::T, x::T, limit, side) where {T}
    isinf(limit) && return side * max(side * x + T(LINE_STEP), side * edge + (side * x - side * edge) * T(5 // 4))
    return limit + (x - limit) / 4
end
# The length of a line from a to b in units of its charts at a. Far out the poles of P I, P II and P IV are |z|^(-γ) apart.
function _charts_between(A, a, b)
    e = A.problem isa ODE && hasproperty(A.problem.rhs, :f) ? A.problem.rhs.f : nothing
    γ = e isa Equation{1} ? 0.25 : e isa Equation{2} ? 0.5 : e isa Equation{4} ? 1.0 : 0.0
    s = max(1.0, abs(Float64(a)))
    x = max(s, abs(Float64(b)))
    return 1.5max(abs(Float64(b - a)), s / (γ + 1) * ((x / s)^(γ + 1) - 1))
end
function _add!(edges, pieces, u::Transcendent{T}, a::T, b::T, side) where {T}
    c, θ = u.coordinate, _shift(u)
    singular = c isa Exponential ? (zero(T),) : c isa Logistic ? (zero(T), one(T)) : ()
    p, q = T.(real.(_wide_place.(Ref(c), (a, b))))
    p, q = minmax(p, q)
    # Two charts cover about three radii of a line, and among poles they get smaller on the way out.
    A = atlas(u)
    near = (c isa Direct || real(_wide_place(c, b)) > real(_wide_place(c, a))) == (side > 0) ? p : q
    k = PadeTaylor.tryowner(A, complex(near, θ))
    if !isnothing(k) && A[k] isa PadeTaylor.PairChart && _charts_between(A, near, near == p ? q : p) / Float64(A[k].domain.radius) > REACH_CHARTS && !(complex(near == p ? q : p, θ) in A)
        throw(OutOfReach(u.name, side > 0 ? b : a, "no law is known in this direction, and continuation from $(Float64(near)) through the poles or oscillations would take more than $REACH_CHARTS charts. " *
            "`cover!(u, Segment(a, b); maxcharts)` with complex a and b goes as far as you let it."))
    end
    report = cover!(u, Segment(complex(p, θ), complex(q, θ)))
    A = atlas(u)
    if report.covered
        _tabulate!(edges, pieces, _states(A, c), a, b, _line_poles(A, c, a, b, θ); width = min(T(1 // 2), (b - a) / 2), singular)
        return
    end
    # As far as the charts go from the side of the table
    from, to = (c isa Direct || real(_wide_place(c, b)) > real(_wide_place(c, a))) == (side > 0) ? (p, q) : (q, p)
    s = sign(to - from) * T(0.01)
    ζ = from
    while complex(ζ + s, θ) in A
        ζ += s
    end
    x = T(real(position(c, complex(ζ, θ))))
    if abs(ζ - from) > 0.1
        side > 0 ? _tabulate!(edges, pieces, _states(A, c), a, x, _line_poles(A, c, a, x, θ); width = (x - a) / 8, singular) :
                   _tabulate!(edges, pieces, _states(A, c), x, b, _line_poles(A, c, x, b, θ); width = (b - x) / 8, singular)
    else
        push!(edges, side > 0 ? a : b)
    end
    throw(OutOfReach(u.name, side > 0 ? b : a, report.reason === :limit ? "continuation has used $REACH_CHARTS charts and is at $(Float64(x)). `cover!(u, Segment(a, b); maxcharts)` with complex a and b goes as far as you let it." :
        "continuation stops at $(Float64(x)), where the accumulated error reaches the tolerance $(Float64(A.tol)). Ask for a smaller `tol` or for `T = BigFloat`."))
end
# The table between the tails, or about the first germ where there are none
function _first_line(u::Transcendent{T}) where {T}
    c = u.coordinate
    left, right = _tails(u)
    better = _better(u)
    lo, hi = _interval(u, T)
    x = T(get(u.memo, :at, c isa Direct ? 0.0 : 0.5))
    a = isinf(lo) ? x - T(1) : lo + (x - lo) / 2
    b = isinf(hi) ? x + T(1) : hi + (x - hi) / 2
    # As far to both sides in the coordinate
    isfinite(lo) && (b = min(b, lo + 4(x - lo)))
    isfinite(hi) && (a = max(a, hi - 4(hi - x)))
    isempty(better) || ((a, b) = (min(a, T(better[1][1])), max(b, T(better[end][2]))))
    left isa Union{NoTail, LawTail} || (a = _inner(left, -1))
    right isa Union{NoTail, LawTail} || (b = _inner(right, 1))
    left isa LawTail && (a = max(a, left.hi))
    right isa LawTail && (b = min(b, right.lo))
    edges, pieces = T[], Piece{T}[]
    x = a
    for (l, r, states, poles) in better
        x < l && _add!(edges, pieces, u, x, T(l), 1)
        _tabulate!(edges, pieces, states, T(l), T(r), poles; rel = true)
        x = T(r)
    end
    x < b && _add!(edges, pieces, u, x, b, 1)
    return RealLine(edges, pieces, left, right)
end

# --- What else one asks ---------------------------------------------------------

for f in (:defects, :nerve, :pole_radius)
    @eval PadeTaylor.$f(u::Transcendent, args...; kwargs...) = $f(atlas(u), args...; kwargs...)
end
"""
    poles(u::Transcendent)
    zeros(u::Transcendent; value=0)

The poles and zeros in the atlas as it is now, in the variable of the equation. Grow it first with [`cover!`](@ref). For P III, P V and P VI, whose atlas has the coordinate `log z` or `log(z/(1 - z))`,
these are the ones on the principal sheet. `poles(atlas(u))` has those of all sheets that the atlas reaches, in its coordinate.
"""
function PadeTaylor.poles(u::Transcendent; kwargs...)
    haskey(u.memo, :moved) || return _outside(u.coordinate, poles(atlas(u); kwargs...), -1)
    v, m = u.memo[:moved]
    return map(poles(v; kwargs...)) do f
        w = f.location
        z = _moved(m, w)
        # u = a + b v, and w - w₀ = d (z - z₀)(1 - (z - z₀)/z₀ + …) for the inverse, with z₀ - 1 for the quotient
        b, d, s = m isa Inverse ? (z, -w^2, 3) : (1 - z, -(w - 1)^2, -3)
        r = b * f.residue / d + (f.multiplicity == 2 ? s * f.leading / d^2 : zero(d))
        typeof(f)(z, f.multiplicity, b * f.leading / d^f.multiplicity, r, f.error / abs(d), f.small_residue, f.near_zero, f.extrapolated, f.uncertain, f.supported)
    end
end
function Base.zeros(u::Transcendent; value = 0, kwargs...)
    haskey(u.memo, :moved) || return _outside(u.coordinate, zeros(atlas(u); value, kwargs...), 1)
    throw(ArgumentError("The atlas is one of z ↦ $(u.memo[:moved][2] isa Inverse ? "z u(1/z)" : "a quotient of u"). Give the solution at a point of (0, 1)."))
end
_outside(::Direct, fs, side) = fs
function _outside(c::Coordinate, fs, side)
    return map(filter(f -> -π < imag(f.location) <= π, fs)) do f
        z = position(c, f.location)
        s, m = speed(c, z), f.multiplicity
        ds = c isa Logistic ? 1 - 2z : one(z)
        residue = s * (f.residue + (m == 2 && side < 0 ? f.leading * ds : zero(z)))
        typeof(f)(z, m, f.leading * s^(-side * m), residue, f.error * abs(s), f.small_residue, f.near_zero, f.extrapolated, f.uncertain, f.supported)
    end
end
PadeTaylor.compare(u::Transcendent, v::Union{Transcendent, Atlas}, args...; kwargs...) = compare(atlas(u), atlas(v), args...; kwargs...)
PadeTaylor.compare(u::Atlas, v::Transcendent, args...; kwargs...) = compare(u, atlas(v), args...; kwargs...)
for f in (:germ_at, :owner, :tryowner, :chordal_error_at, :coverage, :iscovered, :containing)
    @eval PadeTaylor.$f(u::Transcendent, args...; kwargs...) = PadeTaylor.$f(atlas(u), args...; kwargs...)
end
Base.in(z::Number, u::Transcendent) = z in atlas(u)
Base.length(u::Transcendent) = length(atlas(u))
Base.getindex(u::Transcendent, i::Integer) = atlas(u)[i]
Base.firstindex(::Transcendent) = 1
Base.lastindex(u::Transcendent) = length(u)
Base.iterate(u::Transcendent, args...) = iterate(atlas(u), args...)
Base.eltype(::Type{<:Transcendent}) = Chart
# The fields of the atlas
function Base.getproperty(u::Transcendent, s::Symbol)
    return s in (:problem, :maker, :charts, :index, :ids, :other, :tol, :germ_tol, :scale) ? getproperty(atlas(u), s) : getfield(u, s)
end

"""
    painleve(equation, z, (u, v); T=Float64, tol=1e-12, kwargs...)

The solution of a Painlevé equation with the value `u` and the derivative `v` at `z`, as a [`Transcendent`](@ref). `equation` is one of `PI()`, `PII(α)`, `PIII(α, β, γ, δ)`, `PIV(α, β)`, `PV(α, β, γ, δ)`
and `PVI(α, β, γ, δ)`. For P III and P V the branch is that of `log z`, and `u(z; turns = 1)` is on the next sheet. For P VI it is that of `log(z/(1 - z))`. See [`pvi_surface`](@ref) for all sheets of P VI.

    u = painleve(PII(1//3), 0, (0.2, -0.1))
    u(1.5), u'(1.5)
    poles(u)
"""
function painleve(e::Equation{K}, z::Number, (u, v)::NTuple{2, Number}; T::Type = Float64, tol = T === Float64 ? 1e-12 : T(10)^-30, error = (0, 0), kwargs...) where {K}
    coordinate(e) isa Direct || throw(ArgumentError("Give the equation in z itself."))
    c = K in (3, 5) ? Exponential() : K == 6 ? Logistic() : Direct()
    f = _plain(c isa Direct ? e : incoordinate(e, c))
    real_data = all(isreal, (z, u, v, parameters(e)...))
    name = "painleve($(_shown(e)), $z, ($u, $v))"
    K == 6 && isreal(z) && !(0 <= real(z) <= 1) && return _pvi_outside(e, real(z), (u, v), name; T, tol, error, kwargs...)
    W = _widen_real(T)
    build = function ()
        w = complex(W(real(z)), W(imag(z)))
        ζ = _wide_place(c, iszero(imag(w)) ? real(w) : w)
        ζ₀ = Complex{T}(_narrow(ζ))
        k = c isa Direct ? one(w) : speed(c, w)
        s = (complex(W(real(u)), W(imag(u))), complex(W(real(v)), W(imag(v))) * k)
        given = T.((error[1], error[2] * abs(_narrow(k))))
        # log z is rounded to a number of the atlas, and the state moves with it.
        δ = c isa Direct ? zero(ζ) : ζ₀ - ζ
        if !iszero(δ)
            j = PadeTaylor.jet(ODE(f), ζ, s, one(W), 4)
            s = (evalpoly(δ, j.coefficients), evalpoly(δ, derivative(j).coefficients))
        end
        # Continuation needs room above the errors that it starts with.
        room = iszero(maximum(given)) ? (;) : (; germ_tol = clamp(1000maximum(given), T(tol)^2, T(tol) / 100))
        return Atlas(ODE(f), Germ(ζ₀, s; error = given .+ T.(4 .* eps(W) .* abs.(s))); tol = T(tol), scale = one(T), room..., kwargs...)
    end
    key = _key(name, parameters(e), (z, u, v), (; tol, kwargs...))
    self = Ref{Any}()
    ends = K == 6 ? _pvi_ends(self, e, T) : Ends()
    self[] = Transcendent{T}(build, name; ends, coordinate = c, isreal = real_data, at = real(z), key = error == (0, 0) ? key : "")
    return self[]
end

# The symmetries of P VI that permute 0, 1 and ∞ (https://dlmf.nist.gov/32.7.vii), as maps to a solution v at w:
#     Inverse:  w = 1/z,        u(z) = z v(w)
#     Quotient: w = z/(z - 1),  u(z) = z - (z - 1) v(w)
struct Inverse end
struct Quotient end
_half(x) = x isa Union{Integer, Rational} ? 1 // 2 : oftype(x, 0.5)
_moved(::Inverse, e::Equation{6}) = ((α, β, γ, δ) = parameters(e); PVI(α, β, _half(δ) - δ, _half(γ) - γ))
_moved(::Quotient, e::Equation{6}) = ((α, β, γ, δ) = parameters(e); PVI(α, δ - _half(δ), γ, β + _half(β)))
_inv(z) = conj(z) / abs2(z)
_moved(::Inverse, z::Number) = _inv(z)
_moved(::Quotient, z::Number) = z * _inv(z - 1)
# The state (u, u′) at z to (v, v′) at w. Both maps are their own inverses.
_moved(::Inverse, z, (u, v)) = (u * _inv(z), u - z * v)
_moved(::Quotient, z, (u, v)) = ((z - u) * _inv(z - 1), (z - 1) * (v - 1) + z - u)
# An error of the state likewise
_moved_error(::Inverse, z, (a, b)) = (a / abs(z), a + abs(z) * b)
_moved_error(::Quotient, z, (a, b)) = (a / abs(z - 1), a + abs(z - 1) * b)
# (u, u′, δu, δu′) at z, where u is v moved by m
function _through(v::Transcendent{T}, m, z) where {T}
    w = _moved(m, z)
    s = derivatives(v, w, Val(2))
    a, b = _moved(m, w, s)
    δ = PadeTaylor.error_at(v, w)
    size = max(one(T), abs(s[2])) # of the slope, for the error of it, which has no estimate of its own here
    e, f = _moved_error(m, w, (δ + 2eps(T) * (abs(s[1]) + abs(w * s[2])), δ * size + 4eps(T) * size))
    return a, b, e, f
end

# A solution that is given at a real z > 1 or z < 0 is best seen from there: cut along (-∞, 1] or [0, ∞), not along (1, ∞) and (-∞, 0).
# One of the symmetries takes the interval to (0, 1) and its ends to 0 and 1.
function _pvi_outside(e, z, state, name; T, error, kwargs...)
    m = z > 1 ? Inverse() : Quotient()
    v = painleve(_moved(m, e), _moved(m, z), _moved(m, z, state); T, error = _moved_error(m, z, error), kwargs...)
    lo, hi = z > 1 ? (one(T), T(Inf)) : (T(-Inf), zero(T))
    tail = LawTail{T}(lo, hi, x -> _through(v, m, T(x)))
    u = Transcendent{T}(() -> atlas(v), name; ends = Ends(; left = tail, right = tail, law = (z, turns) -> _through(v, m, Complex{T}(z))),
        coordinate = Logistic(), isreal = isreal(v), at = z)
    u.memo[:moved] = (v, m)
    return u
end

# In log(z/(1 - z)) the point z = ∞ is at ±iπ, and charts shrink towards it. So far out a solution u of P VI is read by the inverse, where that is w = 0.
const PVI_FAR = 30
function _pvi_ends(self, e, ::Type{T}) where {T}
    far(z) = _once() do
        u = self[]
        ζ = _place(u, z, 0)
        cover!(u, Point(ζ))
        A = atlas(u)
        ζ in A || throw(OutOfReach(u.name, z, "the accumulated error reaches the tolerance on the way."))
        w = complex(zero(_widen_real(T)), _widen_real(T)(imag(z)))
        g = germ_at(A.problem, A[owner(A, ζ)], _wide_place(u.coordinate, w))
        L = PadeTaylor._error_factor(g.error, 2)
        k = speed(u.coordinate, w)
        δ = Tuple(sqrt(sum(abs2, @view L[i, :])) for i in 1:2)
        a, b = Tuple(g.state)
        painleve(_moved(Inverse(), e), _inv(w), _moved(Inverse(), w, (a, b * _inv(k))); T, tol = A.tol, error = _moved_error(Inverse(), z, (δ[1], δ[2] / abs(_narrow(k)))))
    end
    above, below = far(Complex{T}(PVI_FAR * im)), far(Complex{T}(-PVI_FAR * im))
    law(z, turns) = abs(z) > PVI_FAR && iszero(turns) ? _through(imag(z) >= 0 ? above() : below(), Inverse(), Complex{T}(z)) : nothing
    return Ends(; law)
end
_widen_real(::Type{T}) where {T} = typeof(PadeTaylor._widen(one(T)))
_shown(e::Equation{K}) where {K} = "P" * label(K) * "(" * join(parameters(e), ", ") * ")"

# --- Named solutions -------------------------------------------------------------

# `make(; T, tol, …)` builds the atlas of a named solution. The name and the keywords are the key of its table.
function _named(make, name::String; T::Type = Float64, ends = Ends(), coordinate::Coordinate = Direct(), isreal::Bool = true, at = nothing, types = (), kwargs...)
    key = _key(name, types, T, NamedTuple(kwargs))
    return Transcendent{T}(() -> make(; T, kwargs...), name; ends, coordinate, isreal, at, key)
end
# 0.1f0 is another number than 0.1 and prints as the same, so a key has every number as code, with its type.
_key(name, values...) = string(name, "|", join((string(repr(x), "|", x isa Union{Tuple, NamedTuple} ? typeof.(Tuple(x)) : typeof(x)) for x in values), "|"))
# f() only once
_once(f) = (r = Ref{Any}(nothing); l = ReentrantLock(); () -> lock(() -> (isnothing(r[]) && (r[] = f()); r[]), l))
