# Bäcklund transformations: birational maps of the canonical variables that carry
# a solution to a solution of the equation with other roots. They act on a germ, on
# a jet, on a chart and on an atlas.

export Backlund, generators, reflections, automorphisms, source, target, act, shift, translation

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
source(Φ::Backlund) = Φ.source
target(Φ::Backlund) = Φ.target
PadeTaylor.ODE(Φ::Backlund) = ODE(target(Φ))
Base.show(io::IO, Φ::Backlund) = print(io, isempty(Φ.word) ? "identity" : join(Φ.word, " "), ": ", Equation(Φ.source), " → ", Equation(Φ.target))

function Base.:∘(Ψ::Backlund, Φ::Backlund)
    target(Φ) == source(Ψ) || target(Φ) ≈ source(Ψ) ||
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
    x = raise(r, z, state[1], clear(r, r.coordinate, z, state[2]))
    for g in Φ.word
        x = act(g, r, z, x...)
        r = act(g, r)
    end
    u, w = lower(r, z, x...)
    return u, unclear(r, r.coordinate, z, w)
end

"""
    generators(K)

The reflections and the diagram automorphisms of the root system `K`, by name.
"""
generators(K::Symbol) = (reflections(K)..., automorphisms(K)...)
generators(r::Roots) = generators(kind(r))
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
to vanish. (`n` has four entries for P III, for `a₀, a₁, b₀, b₁`.) Throws if no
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

# --- Charts ---------------------------------------------------------------

"A section `Φ(s)`, read from the value and the derivative of `s`."
struct TransformedSection{F <: Backlund, A} <: PadeTaylor.Approximant
    map::F
    section::A
end
(a::TransformedSection)(z) = first(a.map(z, PadeTaylor.derivatives(a.section, z, Val(2))))
PadeTaylor.derivatives(a::TransformedSection, z, ::Val{1}) = (a(z),)
PadeTaylor.derivatives(a::TransformedSection, z, ::Val{2}) = a.map(z, PadeTaylor.derivatives(a.section, z, Val(2)))

"""
The error of `Φ(s)`: the errors of `s` and `s′`, times the partial derivatives of `Φ`
at the state, plus the rounding of the state seen through the same derivatives. The
error of `s′` is taken from that of `s`, which grows at most like the power `order`
of the depth.
"""
struct TransformedError{F <: Backlund, C}
    map::F
    chart::C
    order::Int
end
"The value and both partial derivatives of the first component of `Φ`."
function sensitivity(Φ::Backlund, ζ, (u, v))
    x = Φ(ζ, (Series([u, one(u)]), Series([v, zero(v)])))[1]
    y = Φ(ζ, (Series([u, zero(u)]), Series([v, one(v)])))[1]
    return x[0], x[1], y[1]
end
function (e::TransformedError)(t)
    c = e.chart
    ζ = PadeTaylor.from_local(c.coordinate, t)
    u, v = PadeTaylor.derivatives(c, ζ, Val(2))
    x, xu, xv = sensitivity(e.map, ζ, (u, v))
    δ = PadeTaylor.error_at(c, ζ)
    r = abs(PadeTaylor.local_derivative(c.coordinate, ζ)) * (e.order + 1) / max(abs(t), oftype(abs(t), 1 // 8))
    ϵ = 4 * (length(e.map.word) + 2) * eps(typeof(float(real(x))))
    return abs(xu) * (δ + ϵ * abs(u)) + abs(xv) * (r * δ + ϵ * abs(v)) + ϵ * abs(x)
end
jetorder(a) = hasproperty(a, :order) ? a.order : 30

"""
    map(Φ::Backlund, chart)
    map(Φ::Backlund, atlas)

The Bäcklund transform of a section, on the same domain. A chart of a solution of
`source(Φ)` becomes a chart of a solution of `target(Φ)`, with the error carried
through the derivatives of `Φ` at each point.
"""
function Base.map(Φ::Backlund, c::Chart)
    return Chart(c.coordinate, TransformedSection(Φ, c.approximant), TransformedError(Φ, c, jetorder(c.approximant)),
                 nothing, (; source = c, map = Φ), c.sheet, c.domain, c.germ_domain)
end
Base.map(Φ::Backlund, A::Atlas) = PadeTaylor._transform(c -> map(Φ, c), A, ODE(target(Φ)))
