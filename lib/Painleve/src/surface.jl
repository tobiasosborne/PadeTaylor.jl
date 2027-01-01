# Atlases on the universal cover of the surface of a Painlevé VI solution, sheet by sheet.

"""
    PVISurface

A solution of Painlevé VI on many sheets over the sphere without `0`, `1` and `∞`, from [`pvi_surface`](@ref). `S(z; sheet)`
is its value over `z` after the loops of `sheet`, a `SheetWord` whose letter `1` is a turn about `0` and `2` one about `1`,
both anticlockwise. `S.sheets[word]` is the atlas of one sheet in the coordinate `τ`.

Every sheet lies over the same fundamental domain `|Re τ| ≤ 1`, `|τ ± 1/2| ≥ 1/2` of the group `Γ(2)`, without the cusps,
because the equation in `τ` is invariant under the group. So each sheet has charts of the same size, however deep it lies.
"""
struct PVISurface{E,A}
    equation::E
    sheets::Dict{SheetWord,A}
    height::Float64
end
Base.length(S::PVISurface) = length(S.sheets)
Base.show(io::IO, S::PVISurface) = print(io, "PVISurface(", length(S), " sheets, ", sum(length, values(S.sheets)), " charts)")
# τ over z in the numbers of the sheets
function _ground(S, z)
    C = typeof(center(first(first(values(S.sheets)))))
    return C(locate(Modular(), convert(promote_type(C, typeof(complex(float(z)))), z)))
end
# How far the solution moves on the sphere when τ moves by δ, which is of the size of its rounding
function _moved(A, τ, δ)
    h = 1e-6 * imag(τ)
    τ + h in A || (h = -h)
    return chordal(homogeneous(A, τ), homogeneous(A, τ + h)) / abs(h) * abs(δ)
end
(S::PVISurface)(z::Number; sheet = SheetWord()) = S.sheets[sheet](_ground(S, z))
PadeTaylor.homogeneous(S::PVISurface, z::Number; sheet = SheetWord()) = homogeneous(S.sheets[sheet], _ground(S, z))
# With the change of the solution over the distance by which τ was rounded
function PadeTaylor.chordal_error_at(S::PVISurface, z::Number; sheet = SheetWord())
    A, τ = S.sheets[sheet], _ground(S, z)
    δ = setprecision(() -> typeof(τ)(locate(Modular(), big(complex(z))) - big(τ)), BigFloat, 2precision(real(τ)) + 64)
    return chordal_error_at(A, τ) + _moved(A, τ, δ)
end

# Whether τ lies in the fundamental domain with the cusps cut off at the height Y
_in_sheet(τ, Y, ε = 1e-12) = abs(real(τ)) <= 1 + ε && abs(τ - 0.5) >= 0.5 - ε && abs(τ + 0.5) >= 0.5 - ε && _below_cusps(τ, Y, ε)
_below_cusps(τ, Y, ε = 1e-12) = all(t -> imag(t) <= Y + ε, (τ, -1 / τ, -1 / (τ - 1), -1 / (τ + 1)))
# The same region as a union of boxes whose size follows the height
function _sheet_region(::Type{R}, Y) where {R}
    boxes = Box{R}[]
    function split(x0, x1, y0, y1)
        inside = [_in_sheet(complex(x, y), Y) for x in range(x0, x1; length = 5), y in range(y0, y1; length = 5)]
        small = x1 - x0 <= max(y0, 1 / 16) / 8
        small && !any(inside) && return nothing
        if small || all(inside)
            push!(boxes, Box(R(x0), R(x1), R(y0), R(y1)))
        else
            x, y = (x0 + x1) / 2, (y0 + y1) / 2
            foreach(b -> split(b...), ((x0, x, y0, y), (x, x1, y0, y), (x0, x, y, y1), (x, x1, y, y1)))
        end
        return nothing
    end
    foreach(((x, y),) -> split(x, x + 1.0, y, y + 1.0), Iterators.product(-1.0:0.0, 0.0:ceil(Y)-1))
    return UnionDomain(boxes)
end

# The points of a side of the domain, on the sheet w k, where a germ may come over from the sheet w, or points that lie
# deeper in the sheet w by the fraction δ
function _side(k, Y, δ = 0.0)
    points = abs(k) == 1 ? [(complex(-sign(k), y), -sign(k) * δ * y) for y in range(0.5, Y; length = 24)] :
             [(0.5 * (sign(k) + cispi(θ)), -0.5δ * cispi(θ)) for θ in range(0.1, 0.9; length = 33)]
    return [τ + d for (τ, d) in points if _below_cusps(τ, Y)]
end
# dτ′/dτ for τ′ = turn(τ)
_turn_speed(k, τ) = abs(k) == 1 ? one(τ) : 1 / (1 - sign(k) * 2τ)^2

# The germ on the sheet w k that the atlas of the sheet w gives with the least error, and clear of poles and of the
# values 0, 1, z, where the equation divides by nothing. Germ discs are smaller than the discs for reads, so the side itself
# may lie in none of them. Then the germ comes from deeper in the sheet w.
function _cross(A, k, Y)
    for δ in (0.0, 0.05, 0.1, 0.2, 0.3, 0.4)
        g = _cross(A, k, Y, δ)
        isnothing(g) || return g
    end
    error("No germ leads over the side $k of a sheet with $(length(A)) charts.")
end
function _cross(A, k, Y, δ)
    best = nothing
    divisors = PadeTaylor._divisors(A.problem)
    for s in _side(k, Y, δ)
        τ = oftype(center(first(A)), s)
        t = turn(Modular(), PadeTaylor._widen(τ), (k,)) # on the sheet w
        p = PadeTaylor._narrow(t)
        for i in PadeTaylor.containing(A, p)
            c = A[i]
            p in c.germ_domain || continue
            r = Float64(c.domain.radius)
            clear = min(PadeTaylor._clearance(c.germ_domain, p),
                        PadeTaylor._divisor_distance(divisors, ComplexF64(p), PadeTaylor._components_at(A.problem, c, p), 1e-6r)) / r
            g = germ_at(A.problem, c, t)
            f = _turn_speed(k, PadeTaylor._widen(τ))
            e = PadeTaylor._error_factor(g.error, 2)
            e = [1, PadeTaylor._narrow(f)] .* e
            score = (min(clear, 0.3) / 0.3)^2 / (PadeTaylor._total(e) + A.germ_tol)
            (isnothing(best) || score > first(best)) && (best = (score, Germ(τ, (g.state[1], g.state[2] * f); error = e)))
        end
    end
    return isnothing(best) ? nothing : last(best)
end

# The equation in τ, the germ of the first sheet, and a function that grows a sheet from a germ
function _sheet_grower(e, z, state, height, T, tol, germ_tol, kernel)
    q = incoordinate(e, Modular())
    eq = ODE(q)
    Y = Float64(height)
    region = _sheet_region(T, Y)
    exact = setprecision(BigFloat, max(precision(BigFloat), 160)) do
        # The germ at a point of type T close to τ(z): the solution itself is carried there by one jet.
        τ = locate(Modular(), big(complex(z)))
        u, v = big.(complex.(state))
        t = Complex{T}(τ)
        h = big(t) - τ
        j = jet(eq, τ, (u, v * speed_at(Modular(), τ)), big(0.25) * imag(τ), 24)
        r = h / (big(0.25) * imag(τ))
        (t, (sum(n -> j[n] * r^n, 0:24), sum(n -> n * j[n] * r^(n - 1), 1:24) / (big(0.25) * imag(τ))))
    end
    wide = T === Float64 ? x -> Complex(Twofold(real(x)), Twofold(imag(x))) : Complex{T}
    seed = Germ(exact[1], wide.(exact[2]))
    function grow(g, w, tasks)
        A = Atlas(eq, g; kernel, tol = T(tol), germ_tol = T(germ_tol), scale = one(T))
        r = cover!(A, region; maxcharts = 10^5, tasks)
        iscovered(r) || error("The sheet $(w.letters) stalled with $(length(A)) charts. Left open: $(coverage(A, region))")
        return A
    end
    return q, seed, grow, Y
end

"""
    pvi_surface(e, z, (u, u′); turns=3, words, height=2, T=Float64, tol, germ_tol, kernel)

The solution of Painlevé VI `e = PVI(α, β, γ, δ)` with the value `u` and the derivative `u′ = du/dz` at `z`, on the sheets of
all `words`: by default, those of at most `turns` loops. On every sheet it covers the points with `|z|`, `|1/z|` and
`|1 - z|` above about `16 exp(-π height)`, and as much of a neighbourhood of `∞`.

The sheets form a tree. Each gets its first germ from the sheet one loop before it, by a deck transformation of `τ`, and
the sheets of one length are built at the same time.
"""
function pvi_surface(e::Equation{6}, z::Number, state; turns::Integer = 3, words = _words(turns), height = 2, T::Type = Float64,
                     tol = T === Float64 ? 1e-12 : T(10)^-50, germ_tol = T === Float64 ? 1e-23 : T(tol) / T(10)^10,
                     kernel = T === Float64 ? PadeKernel(20, 20) : PadeKernel(44, 44))
    q, seed, grow, Y = _sheet_grower(e, z, state, height, T, tol, germ_tol, kernel)
    words = _with_prefixes(words)
    first_sheet = grow(seed, SheetWord(), Threads.nthreads())
    sheets = Dict(SheetWord() => first_sheet)
    for n in 1:maximum(w -> length(w.letters), words; init = 0)
        todo = filter(w -> length(w.letters) == n, words)
        tasks = cld(2Threads.nthreads(), max(1, length(todo)))
        made = map(w -> Threads.@spawn(begin
            l = w.letters
            A = sheets[SheetWord(l[1:end-1])]
            grow(_cross(A, l[end], Y), w, tasks)
        end), todo)
        for (w, m) in zip(todo, made)
            sheets[w] = fetch(m)
        end
    end
    return PVISurface(q, sheets, Y)
end
_with_prefixes(words) = unique!([SheetWord(w.letters[1:n]) for w in words for n in 0:length(w.letters)])

"""
    seams(S::PVISurface) -> [(; sheet, side, defect, error)]

Where two sheets meet, the solution is read from both, at points along the side. `error` is the sum of the stated errors and
of the change of the solution over the distance by which the turned point was rounded.
"""
function seams(S::PVISurface)
    out = @NamedTuple{sheet::SheetWord, side::Int, defect::Float64, error::Float64}[]
    for (w, B) in S.sheets
        isempty(w.letters) && continue
        k = last(w.letters)
        A = S.sheets[SheetWord(w.letters[1:(end - 1)])]
        for s in _side(k, S.height)
            τ = oftype(center(first(A)), s)
            exact = turn(Modular(), PadeTaylor._widen(τ), (k,))
            t = PadeTaylor._narrow(exact)
            t in A && τ in B || continue
            t + 1e-6imag(t) in A || t - 1e-6imag(t) in A || continue
            moved = _moved(A, t, PadeTaylor._narrow(exact - t))
            d = chordal(homogeneous(A, t), homogeneous(B, τ))
            push!(out, (; sheet = w, side = k, defect = Float64(d), error = Float64(chordal_error_at(A, t) + chordal_error_at(B, τ) + moved)))
        end
    end
    return out
end
"All reduced words of at most `n` loops about 0 and 1."
function _words(n)
    out = [SheetWord()]
    layer = out
    for _ in 1:n
        layer = [SheetWord([w.letters; k]) for w in layer for k in (1, -1, 2, -2) if isempty(w.letters) || last(w.letters) != -k]
        append!(out, layer)
    end
    return out
end

"""
    disc_sheets(ε) -> Vector{SheetWord}

The sheets that can be seen on the disc `w = (τ - i)/(τ + i)`, where the whole surface of a Painlevé VI solution is one picture: those whose tile, an
ideal quadrilateral, is wider than `ε`. Use them as the `words` of [`pvi_surface`](@ref).
"""
function disc_sheets(ε::Real)
    ε > 0 || throw(ArgumentError("The width must be positive."))
    function width(word)
        cusps = map(((p, q),) -> begin # the turns of `turn` on the rational point p/q
            for k in reverse(word.letters)
                p, q = abs(k) == 1 ? (p + 2sign(k) * q, q) : (p, q - 2sign(k) * p)
            end
            complex(p, -q) / complex(p, q)
        end, ((-1, 1), (0, 1), (1, 1), (1, 0)))
        return maximum(abs(a - b) for a in cusps for b in cusps)
    end
    out = [SheetWord()]
    layer = out
    while !isempty(layer)
        layer = [SheetWord([w.letters; k]) for w in layer for k in (1, -1, 2, -2) if isempty(w.letters) || last(w.letters) != -k]
        append!(out, filter!(w -> width(w) > ε, layer))
    end
    return out
end
