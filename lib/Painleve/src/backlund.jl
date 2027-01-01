# Bäcklund transformations: birational maps of the canonical variables that carry
# a solution to a solution of the equation with other roots. They act on a germ, on
# a jet, and on an atlas. Every formula is checked in test/backlund.jl in rational arithmetic.

export Backlund, generators, reflections, automorphisms, source, target, translation

"""
    Backlund(roots, word...)
    Backlund(equation, word...)

The Bäcklund transformation that applies the generators in `word`, the first one
first, to solutions of the equation with the given roots. `target(Φ)` holds the
roots of the equation of the result. `Φ(ζ, (u, v))` maps the state `(u, du/dζ)` at
`ζ`, where all of these may be numbers or series. `map(Φ, chart)` and
`map(Φ, atlas)` transform charts and atlases.

`generators(K)` lists the names for the root system `K`: the reflections `s₀, s₁, …`
of the affine Weyl group (`:s0`, `:s1`, …, and `:t0`, `:t1` for the second factor of
P III) and the diagram automorphisms. `Ψ ∘ Φ` and `inv(Φ)` are Bäcklund
transformations again.

```jldoctest; setup = :(using Painleve)
julia> Φ = Backlund(PII(1 // 3), :s1)
s1: PII(1//3) → PII(-4//3)

julia> Φ(1 // 1, (1 // 1, 1 // 2))
(4//3, -10//9)
```
"""
struct Backlund{R <: Roots, S <: Roots}
    word::Vector{Symbol}
    source::R
    target::S
end
function Backlund(r::Roots, word::Symbol...)
    return Backlund(collect(Symbol, word), r, foldl((s, g) -> act(g, s), word; init = r))
end
Backlund(r::Roots, word::AbstractVector{Symbol}) = Backlund(r, word...)
Backlund(e::Equation, word...) = Backlund(Roots(e), word...)
"""
    Backlund(from::Equation, to::Equation; longest=12)

A shortest word of generators that takes solutions of one equation to solutions of the other. The parameters have to be exact. Throws if no word up to the length `longest` does it.
"""
function Backlund(from::Equation, to::Equation; longest::Integer = 12)
    r = Roots(from)
    words, front = Dict{Tuple, Vector{Symbol}}(r.a => Symbol[]), [r]
    for n in 0:longest
        for s in front
            Equation(s) == to && return Backlund(r, words[_mark(s, r)])
        end
        next = similar(front, 0)
        for s in front, g in generators(r)
            t = act(g, s)
            haskey(words, _mark(t, r)) && continue
            words[_mark(t, r)] = [words[_mark(s, r)]; g]
            push!(next, t)
        end
        front = next
    end
    throw(ArgumentError("No word of up to $longest generators takes $from to $to."))
end
# The roots, with the scales where these have changed
_mark(s::Roots, r::Roots) = s.scale == r.scale ? s.a : (s.a..., s.scale...)
"""
    source(Φ), target(Φ)

The equation whose solutions the transformation takes, and the one whose solutions it gives.
"""
source(Φ::Backlund) = Φ.source
target(Φ::Backlund) = Φ.target
PadeTaylor.ODE(Φ::Backlund) = ODE(target(Φ))
Base.show(io::IO, Φ::Backlund) = print(io, isempty(Φ.word) ? "identity" : join(Φ.word, " "), ": ", Equation(Φ.source), " → ", Equation(Φ.target))

function Base.:∘(Ψ::Backlund, Φ::Backlund)
    target(Φ) == source(Ψ) ||
        throw(ArgumentError("The first transformation ends at $(target(Φ)) and the second starts at $(source(Ψ))."))
    return Backlund([Φ.word; Ψ.word], Φ.source, Ψ.target)
end
function Base.inv(Φ::Backlund)
    word = Symbol[]
    for g in reverse(Φ.word)
        append!(word, fill(g, period(Val(kind(Φ.source)), g) - 1))
    end
    return Backlund(word, Φ.target, Φ.source)
end
"The order of a generator."
period(::Val, g::Symbol) = 2
period(::Val{:IV}, g::Symbol) = g === :π ? 3 : 2
period(::Val{:V}, g::Symbol) = g === :π ? 4 : 2

function (Φ::Backlund)(ζ, state)
    r = Φ.source
    z = position(r.coordinate, ζ)
    x = raise(r, z, state[1], clearing(r, r.coordinate, ζ, z) * state[2])
    for g in Φ.word
        x = act(g, r, z, x...)
        r = act(g, r)
    end
    u, w = lower(r, z, x...)
    return u, w / clearing(r, r.coordinate, ζ, z)
end

"""
    generators(K)

The reflections and the diagram automorphisms of the root system `K`, by name.
"""
generators(K::Symbol) = (reflections(K)..., automorphisms(K)...)
generators(r::Roots) = generators(kind(r))
generators(e::Equation) = generators(Roots(e))
"The reflections `sᵢ` that generate the affine Weyl group of `K`, one per simple root."
reflections(K::Symbol) = K in (:I, :IIID8) ? () : K === :III ? (:s0, :s1, :t0, :t1) :
    (:s0, :s1, :s2, :s3, :s4)[1:(freeroots(Val(K)) + 1)]
"The diagram automorphisms of `K` that keep the independent variable."
automorphisms(K::Symbol) = K === :I ? () : K === :III ? (:π0, :π1, :σ) : K === :V ? (:π, :σ) : K === :VI ? (:π1, :π2, :π3) : (:π,)

@noinline unknown(g, r) = throw(ArgumentError("The root system $(kind(r)) has the generators $(join(generators(r), ", ")), not $g."))
with(r::Roots{K}, a, scale = r.scale) where {K} = Roots{K}(a, scale, r.coordinate)

# --- P II: A₁ -------------------------------------------------------------

function act(g::Symbol, r::Roots{:II})
    a0, a1 = r.a
    g === :s1 && return with(r, (a0 + 2a1, -a1))
    g === :s0 && return with(r, (-a0, a1 + 2a0))
    g === :π && return with(r, (a1, a0))
    return unknown(g, r)
end
function act(g::Symbol, r::Roots{:II}, z, q, p)
    a0, a1 = r.a
    g === :s1 && return q + a1 / p, p
    o = 2q^2 + z - p # vanishes with a₀ as p does with a₁
    g === :π && return -q, o
    g === :s0 && return (y = q - a0 / o; (y, 2y^2 + z - o))
    return unknown(g, r)
end

# --- P III: A₁ + A₁, and its degenerations ---------------------------------
#
# u → -u exchanges a₀ with a₁ and b₀ with b₁. 1/u and -1/u exchange one pair and the
# scales. σ names the same solution with a and b exchanged and the sign of T.

function act(g::Symbol, r::Roots{:III})
    (a0, a1, b0, b1), (μ, ν) = r.a, r.scale
    g === :s0 && return with(r, (-a0, a1 + 2a0, b0, b1))
    g === :s1 && return with(r, (a0 + 2a1, -a1, b0, b1))
    g === :t0 && return with(r, (a0, a1, -b0, b1 + 2b0))
    g === :t1 && return with(r, (a0, a1, b0 + 2b1, -b1))
    g === :π0 && return with(r, (a1, a0, b0, b1), (ν, μ))
    g === :π1 && return with(r, (a0, a1, b1, b0), (ν, μ))
    g === :σ && return with(r, (b0, b1, a0, a1), (-μ, ν))
    return unknown(g, r)
end
function act(g::Symbol, r::Roots{:III}, z, q, p)
    a0, a1, b0, b1 = r.a
    T = time(r, z)
    g === :s1 && return q + a1 / p, p
    g === :t1 && return q + b1 / (p - 1), p
    g === :σ && return -q, 1 - p
    # With m = q p + a₁ and n = q (p - 1) + b₁: 1/u takes p to -q m / T, and -1/u takes 1 - p there.
    g === :π1 && return T / q, -q * (q * p + a1) / T
    g === :π0 && return -T / q, 1 + q * (q * (p - 1) + b1) / T
    if g === :t0 # π1 t1 π1
        x, y = T / q, -q * (q * p + a1) / T
        x += b0 / (y - 1)
        return T / x, -x * (x * y + a1) / T
    elseif g === :s0 # π0 s1 π0
        x, y = -T / q, 1 + q * (q * (p - 1) + b1) / T
        x += a0 / y
        return -T / x, 1 + x * (x * (y - 1) + b1) / T
    end
    return unknown(g, r)
end

# γ = 0. s₀ names the same solution with the other sign of ν.
function act(g::Symbol, r::Roots{:IIID7})
    (a0, a1), (μ, ν) = r.a, r.scale
    g === :s0 && return with(r, (-a0, a1 + 2a0), (μ, -ν))
    g === :s1 && return with(r, (a0 + 2a1, -a1), (μ, -ν))
    g === :π && return with(r, (a1, a0), (μ, -ν))
    return unknown(g, r)
end
function act(g::Symbol, r::Roots{:IIID7}, z, q, p)
    a0, a1 = r.a
    T = time(r, z)
    g === :π && return T * p, -q / T
    g === :s0 && return q, p + (T / q - a0) / q
    if g === :s1 # π s₀ π
        x, y = T * p, -q / T
        y += (-T / x - a1) / x
        return T * y, -x / T
    end
    return unknown(g, r)
end

# γ = δ = 0, u → -β/(α u)
act(g::Symbol, r::Roots{:IIID8}) = g === :π ? r : unknown(g, r)
function act(g::Symbol, r::Roots{:IIID8}, z, q, p)
    g === :π || unknown(g, r)
    T = time(r, z)
    return T / q, -q * (2q * p + 1) / (2T)
end

# --- P IV: A₂ -------------------------------------------------------------

function act(g::Symbol, r::Roots{:IV})
    a, b, c = r.a
    g === :s0 && return with(r, (-a, b + a, c + a))
    g === :s1 && return with(r, (a + b, -b, c + b))
    g === :s2 && return with(r, (a + c, b + c, -c))
    g === :π && return with(r, (b, c, a))
    return unknown(g, r)
end
# fᵢ → fᵢ, fᵢ₊₁ → fᵢ₊₁ + aᵢ/fᵢ, fᵢ₋₁ → fᵢ₋₁ - aᵢ/fᵢ with f₀ + f₁ + f₂ = 2z
function act(g::Symbol, r::Roots{:IV}, z, q, p)
    a, b, c = r.a
    g === :s1 && return q, p + b / q
    g === :s2 && return q - c / p, p
    o = 2z - q - p
    g === :s0 && return (d = a / o; (q + d, p - d))
    g === :π && return p, o
    return unknown(g, r)
end

# --- P V: A₃ --------------------------------------------------------------

function act(g::Symbol, r::Roots{:V})
    a0, a1, a2, a3 = r.a
    g === :s0 && return with(r, (-a0, a1 + a0, a2, a3 + a0))
    g === :s1 && return with(r, (a0 + a1, -a1, a2 + a1, a3))
    g === :s2 && return with(r, (a0, a1 + a2, -a2, a3 + a2))
    g === :s3 && return with(r, (a0 + a3, a1, a2 + a3, -a3))
    g === :π && return with(r, (a1, a2, a3, a0))
    g === :σ && return with(r, (a0, a3, a2, a1), map(-, r.scale))
    return unknown(g, r)
end
function act(g::Symbol, r::Roots{:V}, z, q, p)
    a0, a1, a2, a3 = r.a
    T = time(r, z)
    g === :s0 && return q + a0 / (p + T), p
    g === :s1 && return q, p - a1 / q
    g === :s2 && return q + a2 / p, p
    g === :s3 && return q, p - a3 / (q - 1)
    g === :π && return -p / T, T * (q - 1)
    g === :σ && return 1 - q, -p # 1/u
    return unknown(g, r)
end

# --- P VI: D₄ -------------------------------------------------------------

function act(g::Symbol, r::Roots{:VI})
    a0, a1, a2, a3, a4 = r.a
    g === :s0 && return with(r, (-a0, a1, a2 + a0, a3, a4))
    g === :s1 && return with(r, (a0, -a1, a2 + a1, a3, a4))
    g === :s2 && return with(r, (a0 + a2, a1 + a2, -a2, a3 + a2, a4 + a2))
    g === :s3 && return with(r, (a0, a1, a2 + a3, -a3, a4))
    g === :s4 && return with(r, (a0, a1, a2 + a4, a3, -a4))
    g === :π1 && return with(r, (a3, a4, a2, a0, a1))
    g === :π2 && return with(r, (a4, a3, a2, a1, a0))
    g === :π3 && return with(r, (a1, a0, a2, a4, a3))
    return unknown(g, r)
end
# The automorphisms are the Möbius maps of u that permute 0, 1, z, ∞ in pairs.
function act(g::Symbol, r::Roots{:VI}, z, q, p)
    a0, a1, a2, a3, a4 = r.a
    g === :s0 && return q, p - a0 / (q - z)
    g === :s1 && return q, p
    g === :s2 && return q + a2 / p, p
    g === :s3 && return q, p - a3 / (q - 1)
    g === :s4 && return q, p - a4 / q
    g === :π1 && return z / q, -q * (q * p + a2) / z
    g === :π2 && return (m = q - 1; ((q - z) / m, m * (m * p + a2) / (z - 1)))
    g === :π3 && return (m = q - z; (z * (q - 1) / m, m * (m * p + a2) / (z * (1 - z))))
    return unknown(g, r)
end

# --- Schlesinger shifts ---------------------------------------------------

"""
    translation(roots, n)

The Schlesinger transformation that adds the integers `n` to the roots `a₀, a₁, …`,
as a composition of generators. The sum `Σ mᵢ nᵢ` over the marks of the diagram has
to vanish. (`n` has four entries for P III, for `a₀, a₁, b₀, b₁`. For P IV, where the roots
add up to 2, they are even.) Throws if no
Bäcklund transformation shifts by `n`.

The word is found by walking a generic point, shifted by `n`, back to the
fundamental alcove, one reflection at a time.
"""
function translation(r::Roots{K}, n::Tuple) where {K}
    marks = K === :III ? nothing : K === :VI ? (1, 1, 2, 1, 1) : map(one, r.a)
    level = K === :III ? (n[1] + n[2], n[3] + n[4]) : (sum(marks .* n),)
    all(iszero, level) || throw(ArgumentError("The shift $n moves the null root. Its entries must sum to zero, with weights $(marks)."))
    generic = K === :II || K === :IIID7 ? (4 // 11,) : K === :III ? (4 // 11, 5 // 13) : K === :IV ? (5 // 7, 6 // 11) :
        K === :V ? (2 // 7, 3 // 11, 3 // 13) : (1 // 5, 1 // 7, 2 // 11, 3 // 13)
    # Distinguish the scales too, so that only the true inverse restores the point.
    x = Roots{K}(generic; scale = ntuple(i -> 2i + 1, length(r.scale)))
    y = with(x, x.a .+ n)
    word = Symbol[]
    while true
        i = findfirst(<(0), y.a)
        isnothing(i) && break
        g = reflections(K)[i]
        push!(word, g)
        y = act(g, y)
    end
    # y is the image of x under a diagram automorphism. Undo it.
    tail = alcove(y, x)
    isnothing(tail) && throw(ArgumentError("No Bäcklund transformation shifts the roots of $K by $n."))
    append!(word, tail)
    # The word takes x + n to x, for all x. Run it backwards.
    return inv(Backlund(with(r, r.a .+ n), word))
end
"A word in the diagram automorphisms that takes `y` to `x`."
function alcove(y, x)
    seen = Dict(y => Symbol[])
    queue = [y]
    while !isempty(queue)
        r = popfirst!(queue)
        r == x && return seen[r]
        for g in automorphisms(kind(x))
            s = act(g, r)
            haskey(seen, s) && continue
            seen[s] = [seen[r]; g]
            push!(queue, s)
        end
    end
    return nothing
end

# --- Atlases --------------------------------------------------------------

# The derivative of Φ at a state times each column of its error, by differences with half the digits
function _pushed(Φ::Backlund, ζ, u::NTuple{2}, L)
    v = Φ(ζ, u)
    half = sqrt(eps(real(typeof(u[1]))))
    columns = map(axes(L, 2)) do j
        e = (L[1, j], L[2, j])
        size = maximum(i -> abs(e[i]) / max(abs(u[i]), one(real(u[i]))), 1:2)
        iszero(size) && return zero.(u)
        h = half / size
        w = Φ(ζ, u .+ h .* e)
        (w .- v) ./ h
    end
    return v, columns
end
# The germ of Φ(s) at z from the chart c of s, with the error carried over. `nothing` where s or Φ(s) is not finite.
function _pushed_germ(Φ::Backlund, problem, c, z)
    g = germ_at(problem, c, z)
    u = map(x -> _wide(complex(x)), Tuple(g.state))
    all(isfinite ∘ _narrow, u) || return nothing
    v, columns = _pushed(Φ, _wide(complex(z)), u, map(x -> _wide(complex(x)), PadeTaylor._error_factor(g.error, 2)))
    all(isfinite ∘ _narrow, v) && all(x -> all(isfinite ∘ _narrow, x), columns) || return nothing
    S = typeof(abs(_narrow(v[1])))
    # Roots that are no rational numbers are rounded, and the equation of the result with them.
    own = eltype(Φ.source.a) <: Union{Integer, Rational, Complex{<:Union{Integer, Rational}}} ? zero(S) : 8length(Φ.word) * eps(S)
    e = PadeTaylor._compress(map(x -> own * abs(_narrow(x)), v), map(x -> collect(_narrow.(x)), columns))
    return Germ(g.z, v, e, g.sheet)
end
# How far z is from where the equation divides by zero or the solution is infinite, roughly
_exceptional(::Union{Roots{:I}, Roots{:II}}, ζ) = ()
_exceptional(::Union{Third, Roots{:IV}}, ζ) = (0,)
_exceptional(::Roots{:V}, ζ) = (0, 1)
_exceptional(r::Roots{:VI}, ζ) = (0, 1, position(r.coordinate, ζ))
function _room(r::Roots, ζ, state)
    u, v = ComplexF64.(_narrow.(state))
    d = iszero(v) ? Inf : abs(u / v)
    for x in _exceptional(r, ComplexF64(ζ))
        d = min(d, abs(u - x) / abs(v)) # near z the slope of u - z is not that of u, but of the same size
    end
    return d
end
const MAP_PLACES = [(ρ, cispi(k / 4 + ρ)) for ρ in (0.0, 0.12, 0.25, 0.4) for k in 0:(iszero(ρ) ? 0 : 7)]
_expected(e) = e isa Union{PadeTaylor.KernelFailure, PadeTaylor.JetOverflow, PadeTaylor.UnboundedTail, PadeTaylor.SingularGerm}
# A chart of Φ(s) that contains w, from the state of s at a place near w that is clear of the poles of s and of Φ(s). `sources` are charts of s, the best one first,
# and `makers` the degrees to try, with their workspaces. Takes the first chart of a good size, or else the largest.
function _mapped_chart(Φ, problem, sources, w, after, makers; kwargs...)
    best = nothing
    for (i, c) in sources
        d = PadeTaylor._germ_disc(c.germ_domain)
        R = min(c.domain.radius, d.radius)
        # At the rim of a disc there are values, but no germs.
        near = abs(w - center(c)) < R ? w : oftype(w, center(c) + (w - center(c)) * (0.95R / abs(w - center(c))))
        germs = Tuple{Float64, Any}[]
        for (ρ, v) in MAP_PLACES
            z = near + R * oftype(R, ρ) * oftype(w, v)
            z in c.germ_domain || continue
            g = try
                _pushed_germ(Φ, problem, c, z)
            catch e # next to a pole of s
                _expected(e) || rethrow()
                nothing
            end
            isnothing(g) && continue
            room = _room(Φ.target, z, g.state) / Float64(R)
            push!(germs, (min(room, 0.4) - 0.3ρ, g))
            room > 0.4 && break
        end
        sort!(germs; by = first, rev = true)
        for (_, g) in Iterators.take(germs, 6), (maker, workspace) in makers
            a = try
                PadeTaylor.makechart(maker, after, g; workspace, parent = i, kwargs...)
            catch e
                _expected(e) || rethrow()
                continue
            end
            w in a && !isnothing(a.germ_domain) || continue
            a.domain.radius > R / 2 && return a
            (isnothing(best) || a.domain.radius > best.domain.radius) && (best = a)
        end
    end
    return best
end

"A section `Φ(s)` where no Padé pair of it is built, such as in a sector out to infinity. It has no poles there."
struct TransformedSection{F <: Backlund, P, C} <: PadeTaylor.Approximant
    map::F
    problem::P
    chart::C
end
_transformed(a::TransformedSection, z) = _pushed_germ(a.map, a.problem, a.chart, z)
(a::TransformedSection)(z) = _narrow(_transformed(a, z).state[1])
PadeTaylor.derivatives(a::TransformedSection, z, ::Val{1}) = (a(z),)
PadeTaylor.derivatives(a::TransformedSection, z, ::Val{2}) = _narrow.(_transformed(a, z).state)
struct TransformedError{S <: TransformedSection}
    section::S
end
function (e::TransformedError)(t)
    g = _transformed(e.section, PadeTaylor.from_local(e.section.chart.coordinate, t))
    return sqrt(sum(abs2, @view g.error[1, :])) + 4eps(real(typeof(_narrow(g.state[1])))) * abs(_narrow(g.state[1]))
end

PadeTaylor._charted_poles(c::Chart{<:PadeTaylor.Coordinate, <:TransformedSection}) = filter(f -> false, PadeTaylor._charted_poles(c.approximant.chart))
PadeTaylor._charted_zeros(c::Chart{<:PadeTaylor.Coordinate, <:TransformedSection}, value) =
    throw(ArgumentError("The zeros of a transformed series are not known. Ask for them in an atlas grown from a germ of this one."))

# Even an O(√eps) change in a parameter gives a different image, with
# different germs depending on which chart supplied the original state.
# Accept either exact construction direction. Taking a square root and
# squaring it back may round, so include all choices of signs in Roots(e).
function _matches_source(r::Roots, e::Equation{K}) where {K}
    a = Equation(r)
    a == e && return true
    a isa Equation{K} && coordinate(a) == coordinate(e) || return false
    K <= 2 && return r == Roots(e)
    n = (2, 1, 3, 4)[K - 2]
    return any(s -> r == Roots(e; signs = s), Iterators.product(ntuple(_ -> (1,-1), n)...))
end
"""
    map(Φ::Backlund, A::Atlas)
    map(Φ::Backlund, S::PVISurface)

The atlas of the Bäcklund transform `Φ(s)` of the solution `s` in `A`, where `A` has discs. `A` has to be an atlas of the equation of `source(Φ)`.

Every chart of the result is a Padé pair of a solution of `target(Φ)`, built from the image of a state of `s` in a chart of `A`. So it contains its poles, also those where a denominator
of `Φ` vanishes and `s` is regular, and it can grow on by [`cover!`](@ref). Its error is that of `A` at this state times the derivative of `Φ`, and no error is carried from chart to chart.
Series charts, and those out to infinity, are transformed point by point. On a surface every sheet is transformed by itself.

    A = pii_rational(3); cover!(A, Box(-5.0, 5.0, -5.0, 5.0))
    Φ = Backlund(equation(A), :s0)
    B = map(Φ, A)          # the rational solution of the next equation
    poles(B), B.problem
"""
function Base.map(Φ::Backlund, A::Atlas; equation = _equation_of(A), tasks::Integer = Threads.nthreads())
    _matches_source(Φ.source, equation) || throw(ArgumentError("The transformation starts at $(Equation(Φ.source)), and the atlas is one of $equation."))
    after = ODE(Φ.target)
    D = typeof(float(A.tol))
    pairs = filter(i -> A[i] isa PadeTaylor.PairChart && !isnothing(A[i].germ_domain), 1:length(A))
    maker = PadeTaylor._continuation(A.maker)
    maker isa PadeTaylor.Continuation || (maker = A[first(pairs)].provenance.maker)
    B = Atlas(after; maker, tol = A.tol, germ_tol = A.germ_tol, scale = A.scale, T = D)
    for c in A
        c isa PadeTaylor.SeriesChart || !(c.domain isa Disc) || continue
        s = TransformedSection(Φ, A.problem, c)
        glue!(B, Chart(c.coordinate, s, TransformedError(s), nothing, (; source = c, map = Φ), c.sheet, c.domain, nothing); check = false)
    end
    isempty(pairs) && return B
    options = (; tol = A.tol * A.scale, germ_tol = A.germ_tol * A.scale, value_scale = A.scale)
    seed = Germ(A[first(pairs)].germ.z, _pushed(Φ, _wide(complex(center(A[first(pairs)]))), (_wide(one(Complex{D})) / 3, _wide(one(Complex{D})) / 7), zeros(Complex{D}, 2, 0))[1])
    workspaces = [[(m, PadeTaylor.GermWorkspace(after, seed, Complex{D}, PadeTaylor._jet_order(m))) for m in PadeTaylor._degrees(maker)] for _ in 1:tasks]
    build(f, jobs) = PadeTaylor._in_tasks(jobs, workspaces) do v, makers
        numbers, w = f(v)
        _mapped_chart(Φ, A.problem, [(i, A[i]) for i in numbers], w, after, makers; options...)
    end
    foreach(c -> isnothing(c) || glue!(B, c; check = false), build(i -> ((i,), complex(center(A[i]))), pairs))
    # Holes are left where Φ(s) has poles and s has none. The exact cover test finds them. Each is closed by a state of A near it.
    for sheet in unique(A[i].sheet for i in pairs)
        discs = [A[i].domain for i in pairs if A[i].sheet == sheet]
        region = UnionDomain([ClosedDisc(d.center, 0.97 * d.radius) for d in discs])
        cover = Cover(region, [c.domain for c in B if c.sheet == sheet && c.domain isa Disc])
        blocked, frontier = Set{PadeTaylor.Vertex}(), PadeTaylor.Frontier()
        foreach(k -> push!(frontier, (0.0, k)), eachindex(cover.heads))
        source_of(v) = (w = PadeTaylor._location(cover, v); (_nearest_sources(A, w, sheet), w))
        while !iscovered(cover)
            vs = PadeTaylor._round(cover, frontier, blocked, 256, k -> true)
            isempty(vs) && break
            for (v, a) in zip(vs, build(source_of, vs))
                if isnothing(a) || !PadeTaylor.extends(cover, a.domain)
                    push!(blocked, v)
                else
                    glue!(B, a; check = false)
                    push!(cover, a.domain)
                    push!(frontier, (0.0, length(cover.heads)))
                end
            end
        end
        # What is left lies at the rim of A, where it has no germs. There the result grows on by itself.
        iscovered(cover) || length(unique(c.sheet for c in B)) > 1 || cover!(B, region; maxcharts = 1000 + 4length(A))
    end
    return B
end
"""
    map(Φ::Backlund, u::Transcendent)

The image as a [`Transcendent`](@ref), real where `u` and the parameters are. Where a law holds `u` at an end of the real line, the image is read through it.
"""
function Base.map(Φ::Backlund, u::Transcendent{T}; kwargs...) where {T}
    at = get(u.memo, :at, nothing)
    f = Equation(Φ.source)
    L = typeof(PadeTaylor._widen(one(T)))
    # Transformations cancel leading terms, so this takes wide states.
    function states(x)
        a, b, δa, δb = _wide_read(u, x)
        C = complex(L)
        v, columns = _pushed(Φ, C(x), (C(a), C(b)), C[δa 0; 0 δb])
        δ = [sum(c -> abs(_narrow(c[i])), columns) + 1e-3eps(T) * abs(_narrow(v[i])) for i in 1:2]
        return real(v[1]), real(v[2]), δ[1], δ[2]
    end
    tail(side) = function (::Type{T}) where {T}
        u.coordinate isa Direct && isreal(u) || return nothing
        t = _tails(u)[side < 0 ? 1 : 2]
        t isa NoTail && return nothing
        x = _inner(t, side)
        return side < 0 ? LawTail{T}(T(-Inf), x, states) : LawTail{T}(x, T(Inf), states)
    end
    # Where u has states with relative errors, its image is better read through them as well.
    better() = [(a, b, states, Tuple{BigFloat, Int}[]) for (a, b, _, poles) in _better(u) if isempty(poles)]
    real_image = isreal(u) && all(isreal, parameters(Equation(Φ.target)))
    v = Transcendent{T}(() -> map(Φ, atlas(u); kwargs...), "map($Φ, $u)"; ends = Ends(; left = tail(-1), right = tail(1), better = isnothing(u.ends.better) ? nothing : better), coordinate = u.coordinate, isreal = real_image, at)
    haskey(u.memo, :moved) || isempty(kwargs) && (v.memo[:source] = (Φ, u))
    return v
end
# The Padé charts of A that contain w, the one in which it lies deepest first
function _nearest_sources(A, w, sheet)
    found = filter(i -> A[i].sheet == sheet && A[i] isa PadeTaylor.PairChart && !isnothing(A[i].germ_domain), PadeTaylor.containing(A, w))
    return first(sort!(found; by = i -> abs(w - center(A[i])) / A[i].domain.radius), 4)
end
function Base.map(Φ::Backlund, S::PVISurface; kwargs...)
    _matches_source(Φ.source, S.equation) ||
        throw(ArgumentError("The transformation starts at $(Equation(Φ.source)), and the surface is one of $(S.equation)."))
    return PVISurface(Equation(Φ.target), Dict(w => map(Φ, A; S.equation, kwargs...) for (w, A) in S.sheets), S.height)
end
