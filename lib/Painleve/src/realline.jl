# A solution on the real line as a table of short pieces, for reads as fast as those of the classical functions. On each piece
#
#     u(x) = N(s) / D(s),   s = (x - centre) / halfwidth ∈ [-1, 1],
#
# with a polynomial N of degree PIECE_DEGREE and D = 1, or D the factor of the one real pole on the piece or next to it. The pieces are fitted
# to states and their errors, whatever gives these: charts, a series, a law at a singular point.

const PIECE_DEGREE = 13
const PIECE_NODES = 18

struct Piece{T}
    centre::T
    rate::T # 1/halfwidth
    n::NTuple{PIECE_DEGREE + 1, T}
    d::NTuple{3, T}
    error::T  # |δu| ≤ error / D²
    slope::T  # |δu′| ≤ slope / |D|³
end
"What holds the solution beyond the pieces, out to ±∞ or down to a singular point. See [`AlgebraicTail`](@ref), [`AiryTail`](@ref)."
abstract type Tail{T} end
struct NoTail{T} <: Tail{T} end
Base.in(x, ::NoTail) = false

# --- Tails -------------------------------------------------------------------

"""
    AlgebraicTail(from, side, root, lead, step, coefficients, error)

`u(x) = y^lead Σ cₖ y^(-k step)` with `y = |x|^(1/root)`, on the `side` `±1` from the distance `from` on, with the relative error `error`.
"""
struct AlgebraicTail{T} <: Tail{T}
    from::T
    side::Int
    root::Int
    lead::Int
    step::Int
    c::Vector{T}
    error::T
end
Base.in(x, t::AlgebraicTail) = x * t.side >= t.from
@inline _root(y, q) = q == 1 ? y : q == 2 ? sqrt(y) : q == 3 ? cbrt(y) : y^(one(y) / q)
function _state(t::AlgebraicTail{T}, x) where {T}
    r = abs(x)
    isinf(r) && return (t.lead == 0 ? t.c[1] : t.lead > 0 ? t.c[1] * T(Inf) : zero(T)), (t.lead > t.root ? t.side * t.c[1] * T(Inf) : zero(T))
    y = _root(r, t.root)
    w = inv(y)^t.step
    u = v = zero(T)
    for k in length(t.c):-1:1
        u = muladd(u, w, t.c[k])
        v = muladd(v, w, t.c[k] * (t.lead - (k - 1) * t.step))
    end
    l = t.lead >= 0 ? y^t.lead : inv(y)^(-t.lead)
    return l * u, t.side * l * v / (t.root * r)
end
_value(t::Tail, x) = _state(t, x)[1]
function _errors(t::AlgebraicTail{T}, x) where {T}
    u, v = _state(t, x)
    # The error is one of rounding, and one that decays like a power or an exponential, which is at most as large where the tail begins.
    r = T(t.from) / max(abs(x), T(t.from))
    return t.error * abs(u), t.error * (abs(v) + abs(u) * max(one(T), abs(t.from)) * r^20)
end

"""
    AiryTail(from, k, ...)

`k Ai(x)` for `x ≥ from`, where the square of it does not count any more against 1: the solutions of `q″ = xq + 2q³` that decay, with a relative error.
"""
struct AiryTail{T} <: Tail{T}
    from::T
    k::T
    a::Vector{T} # Ai(x) = exp(-t) / (2√π x^(1/4)) Σ aₖ t^(-k), and Ai′ likewise with b
    b::Vector{T}
    error::T
end
Base.in(x, t::AiryTail) = x >= t.from
function AiryTail(k::Real, ::Type{T}; from = T(10)) where {T}
    a, b = [big(1.0)], [big(1.0)]
    for n in 1:20
        push!(a, -last(a) * ((6n - 5) * (6n - 1)) / (72n))
        push!(b, last(a) * (6n + 1) / (1 - 6n))
    end
    return AiryTail{T}(from, T(k), T.(a), T.(b), T(8eps(T)))
end
function _state(s::AiryTail{T}, x) where {T}
    isinf(x) && return zero(T), zero(T)
    w = PadeTaylor._widen(T(x))
    r = sqrt(w)
    t = 2w * r / 3
    hi = T(t)
    e = exp(-hi) * (1 + T(hi - t)) # the exponent is large, and its rounding would be the largest error
    y, root = inv(hi), sqrt(T(r))
    c = s.k * e / (2sqrt(T(π)))
    return c / root * evalpoly(y, s.a), -c * root * evalpoly(y, s.b)
end
# (u, u′, δu, δu′) at a complex point, or nothing where the square of the solution counts
function _airy_sector_state(s::AiryTail{T}, z::Complex{T}) where {T}
    r = sqrt(z)
    t = 2z * r / 3
    real(t) > 18 || return nothing
    y, root = inv(t), sqrt(r)
    c = s.k * exp(-t) / (2sqrt(T(π)))
    u, v = c / root * evalpoly(y, s.a), -c * root * evalpoly(y, s.b)
    e = s.error + 4eps(T) * abs(t)
    return u, v, e * abs(u), e * abs(v)
end
function _errors(s::AiryTail, x)
    u, v = _state(s, x)
    return s.error * abs(u), s.error * abs(v)
end

"""
    LawTail(lo, hi, states[, limit])

Any other law on `[lo, hi]`, as `states(x) -> (u, u′, δu, δu′)`: a closed form, or the waves at an oscillatory end. It is read point by point.
"""
struct LawTail{T} <: Tail{T}
    lo::T
    hi::T
    states::Any
    limit::T # at ±∞, or NaN if it is not known
end
LawTail{T}(lo, hi, states) where {T} = LawTail{T}(lo, hi, states, T(NaN))
Base.in(x, t::LawTail) = t.lo <= x <= t.hi
@noinline _law(t::LawTail{T}, x) where {T} = isinf(x) ? (t.limit, zero(T), zero(T), zero(T)) : (s = t.states(x); (T(s[1]), T(s[2]), T(s[3]), T(s[4]))::NTuple{4, T})
_state(t::LawTail, x) = _law(t, x)[1:2]
function _errors(t::LawTail{T}, x) where {T}
    u, v, δu, δv = _law(t, x)
    return δu + eps(T) * abs(u), δv + eps(T) * abs(v)
end

const Tails{T} = Union{NoTail{T}, AlgebraicTail{T}, AiryTail{T}, LawTail{T}}
# Where a tail begins, as seen from the middle
_inner(t::Union{AlgebraicTail, AiryTail}, side) = side * t.from
_inner(t::LawTail, side) = side > 0 ? t.lo : t.hi

# --- The table ----------------------------------------------------------------

"""
    RealLine{T}

Pieces over intervals of the real line in increasing order, with a tail at either end. `bins` finds the piece of a point in a few steps.
"""
mutable struct RealLine{T}
    const edges::Vector{T}         # piece i is on [edges[i], edges[i+1]]
    const pieces::Vector{Piece{T}}
    const first::T
    const density::T
    const bins::Vector{Int32}
    const single::Bool
    const left::Tails{T}
    const right::Tails{T}
end
RealLine{T}() where {T} = RealLine{T}(T[], Piece{T}[], zero(T), zero(T), Int32[], false, NoTail{T}(), NoTail{T}())
function RealLine(edges::Vector{T}, pieces::Vector{Piece{T}}, left::Tail{T}, right::Tail{T}) where {T}
    isempty(pieces) && return RealLine{T}(edges, pieces, zero(T), zero(T), Int32[], false, left, right)
    a, b = first(edges), last(edges)
    # Bins that are shorter than every piece if there is room for them: then a bin holds one edge at most.
    shortest = minimum(k -> edges[k + 1] - edges[k], eachindex(pieces))
    fine = 1.01 * Float64((b - a) / shortest) + 1
    single = fine <= 1 << 15
    n = single ? ceil(Int, fine) : 1 << 15
    density = n / (b - a)
    bins = [Int32(clamp(searchsortedlast(edges, a + (k - 1) / density), 1, length(pieces))) for k in 1:(n + 1)]
    push!(bins, Int32(length(pieces)))
    return RealLine{T}(edges, pieces, a, density, bins, single, left, right)
end
Base.isempty(l::RealLine) = isempty(l.pieces)

# The piece of x, or 0
@inline function _piece(l::RealLine{T}, x::T) where {T}
    e = l.edges
    isempty(e) && return 0
    @inbounds (x >= l.first && x <= e[end]) || return 0
    k = unsafe_trunc(Int, (x - l.first) * l.density) + 1
    @inbounds begin
        k = min(k, length(l.bins) - 1)
        i, j = Int(l.bins[k]), Int(l.bins[k + 1])
        # The bins are rounded, so step back once if need be.
        i -= (x < e[i]) & (i > 1)
        if l.single
            i += (x >= e[i + 1]) & (i < length(l.pieces))
            return i
        end
        while i < j && x >= e[i + 1]
            if j - i > 8
                m = (i + j) >> 1
                x >= e[m + 1] ? (i = m + 1) : (j = m)
            else
                i += 1
            end
        end
        return i
    end
end
# The even and the odd powers by themselves: two short chains instead of a long one
@inline function _value(p::Piece, x)
    s = (x - p.centre) * p.rate
    t, c = s * s, p.n
    e = muladd(muladd(muladd(muladd(muladd(muladd(c[13], t, c[11]), t, c[9]), t, c[7]), t, c[5]), t, c[3]), t, c[1])
    o = muladd(muladd(muladd(muladd(muladd(muladd(c[14], t, c[12]), t, c[10]), t, c[8]), t, c[6]), t, c[4]), t, c[2])
    return muladd(o, s, e) / muladd(muladd(p.d[3], s, p.d[2]), s, p.d[1])
end
# u and u′
@inline function _state(p::Piece{T}, x) where {T}
    s = (x - p.centre) * p.rate
    t, c = s * s, p.n
    e = o = de = ds = zero(T)
    Base.Cartesian.@nexprs 7 k -> begin
        # d/dt of both chains
        de = muladd(de, t, e)
        ds = muladd(ds, t, o)
        e = muladd(e, t, c[15 - 2k])
        o = muladd(o, t, c[16 - 2k])
    end
    d, dd = muladd(muladd(p.d[3], s, p.d[2]), s, p.d[1]), muladd(2p.d[3], s, p.d[2])
    u = muladd(o, s, e) / d
    dn = muladd(2s, muladd(ds, s, de), o)
    return u, (dn - u * dd) / d * p.rate
end
@inline function _errors(p::Piece{T}, x) where {T}
    s = (x - p.centre) * p.rate
    d = abs(evalpoly(s, p.d))
    return p.error / d^2, p.slope / d^3
end

# --- Fitting -----------------------------------------------------------------

const _NODES = [cospi((2k - 1) / big(2PIECE_NODES)) for k in PIECE_NODES:-1:1]
# From values at the nodes to the coefficients of the Chebyshev polynomials, and from those to powers
const _FIT = [(2 - (j == 0)) * cospi(j * (2k - 1) / big(2PIECE_NODES)) / PIECE_NODES for j in 0:(PIECE_NODES - 1), k in PIECE_NODES:-1:1]
function _chebyshev_powers(n)
    t = [[1], [0, 1]]
    for j in 2:n
        push!(t, [0; 2t[j]] .- [t[j - 1]; 0; 0])
    end
    return t
end
const _POWERS = _chebyshev_powers(PIECE_DEGREE)

"""
    _fit(states, a, b, poles, T)

A [`Piece`](@ref) on `[a, b]` from `states(x) -> (u, u′, δu, δu′)`, or `nothing` if the interval is too long for its degree. `poles` are the real poles `(p, multiplicity)` near by.
"""
function _fit(states, a::T, b::T, poles, rel = false, last = false) where {T}
    c, h = (a + b) / 2, (b - a) / 2
    W = typeof(PadeTaylor._widen(one(T)))
    # The pole that is closest takes the denominator.
    d = (one(W), zero(W), zero(W))
    if !isempty(poles)
        p, m = argmin(x -> abs(x[1] - c), poles)
        q = (W(p) - W(c)) / W(h)
        if abs(q) < 40
            n = 1 + abs(q)
            d = m == 1 ? (-q / n, 1 / n, zero(W)) : (q^2 / n^2, -2q / n^2, 1 / n^2)
        end
    end
    values = Vector{W}(undef, PIECE_NODES)
    e = s = 0.0
    for (k, t) in enumerate(_NODES)
        x = W(c) + W(h) * W(t)
        u, _, δu, δv = try
            states(x)
        catch e
            e isa PadeTaylor.KernelFailure || rethrow() # the point is a pole
            return nothing
        end
        D = evalpoly(W(t), d)
        values[k] = W(u) * D
        e, s = max(e, Float64(δu) * Float64(D)^2), max(s, Float64(δv) * abs(Float64(D))^3)
    end
    all(isfinite ∘ Float64, values) || return nothing
    isfinite(e) && isfinite(s) || error("A state near $c has no error bound.")
    f = [sum(k -> W(_FIT[j, k]) * values[k], 1:PIECE_NODES) for j in 1:PIECE_NODES]
    size = Float64(maximum(abs, values))
    rest = sum(j -> Float64(abs(f[j])), (PIECE_DEGREE + 2):PIECE_NODES)
    unit = Float64(eps(T))
    rest <= max(unit / 4 * size, rel ? 0.0 : e / 4) || last && rest <= 1e-3size || return nothing
    n = zeros(W, PIECE_DEGREE + 1)
    for j in 0:PIECE_DEGREE, (i, t) in enumerate(_POWERS[j + 1])
        n[i] += t * f[j + 1]
    end
    # Rounding: of the coefficients and the two Horner schemes, and of s next to a pole
    sum_n, sum_d = Float64(sum(abs, n)), Float64(sum(abs, d))
    round = unit * (2sum_n + 3sum_d * size)
    terms = Float64(sum(k -> k * abs(n[k + 1]), 1:PIECE_DEGREE))
    err = e + 2rest + round
    slope = s + (4PIECE_DEGREE^2 * rest + unit * (4terms + 12sum_d * size) + 4round) / Float64(h)
    return Piece{T}(c, 1 / h, Tuple(T.(n)), T.(d), T(err), T(slope))
end
"""
    _tabulate!(edges, pieces, states, a, b, poles, T; width)

Append pieces that cover `[a, b]`. The width adapts to the solution.
"""
function _tabulate!(edges::Vector{T}, pieces, states, a::T, b::T, poles; width = T(1 // 2), rel = false, singular = ()) where {T}
    isempty(edges) && push!(edges, a)
    # Next to a fixed singularity pieces are as short as the distance to it.
    room(x) = minimum(s -> abs(x - s) / 2, singular; init = width)
    x, w = a, room(a)
    while x < b
        y = x + w >= b - w / 8 ? b : x + w
        near = filter(p -> x - 20(y - x) < p[1] < y + 20(y - x), poles)
        # A piece that is tiny by now is taken as it is, with the error that it states.
        p = _fit(states, x, y, near, rel, w < 1e-4 * room(x))
        if isnothing(p)
            w = (y - x) * T(3 // 4)
            w > 1e-9 * room(x) || error("No piece of the real line fits at $x.")
            continue
        end
        push!(pieces, p)
        push!(edges, y)
        x, w = y, (y - x) * T(7 // 4)
    end
    return
end
