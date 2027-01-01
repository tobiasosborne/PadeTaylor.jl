# The algebraic solutions of Painlevé VI whose linear equation has a finite monodromy group, enumerated from the group itself.

"""
    PVIOrbit

What decides an algebraic solution of Painlevé VI: the exponents `theta = (θ₀, θₜ, θ₁, θ∞)` of the linear equation and one monodromy character
for each branch, in `pairs`, as `(tr M₀Mₜ, tr MₜM₁, tr M₀M₁)`. A turn about `0` takes the branch `i` to `loops[1][i]`, one about `1` to
`loops[2][i]`. See [`pvi_finite`](@ref) and [`pvi_algebraic`](@ref). [`branching`](@ref) gives the cycles and the genus.
"""
struct PVIOrbit
    theta::NTuple{4, Rational{Int}}
    pairs::Vector{NTuple{3, BigFloat}}
    loops::NTuple{2, Vector{Int}}
end
Base.length(o::PVIOrbit) = length(o.pairs)
Base.show(io::IO, o::PVIOrbit) = (b = branching(o); print(io, "PVIOrbit(θ = (", join(o.theta, ", "), "), ", length(o), " branches, genus ", b.genus, ")"))

"""
    pvi_orbit(theta, pairs; maxbranches=100) -> PVIOrbit

The orbit of a monodromy character of Painlevé VI under the turns about `0` and `1`. Throws an error if it is longer than `maxbranches`.
`pairs` has to be as precise as `BigFloat` is.
"""
function pvi_orbit(theta, pairs; maxbranches::Integer = 100)
    θ = big.(rationalize.(Int, theta))
    orbit, loops = [NTuple{3, BigFloat}(real.(pairs))], (Int[], Int[])
    i = 1
    while i <= length(orbit)
        for k in 1:2
            p = PadeTaylor._braid_pairs((; theta = θ, pairs = orbit[i]), k)
            j = findfirst(q -> maximum(abs.(p .- q)) < 1e-12, orbit)
            if isnothing(j)
                length(orbit) < maxbranches || error("The orbit has more than $maxbranches characters.")
                push!(orbit, p)
                j = length(orbit)
            end
            push!(loops[k], j)
        end
        i += 1
    end
    return PVIOrbit(Tuple(rationalize.(Int, theta)), orbit, loops)
end

# A binary polyhedral group as unit quaternions: its multiplication table, and the angle r in tr = 2cos(πr/60) of every element
_quaternion(a, b) = (a[1]b[1] - a[2]b[2] - a[3]b[3] - a[4]b[4], a[1]b[2] + a[2]b[1] + a[3]b[4] - a[4]b[3],
    a[1]b[3] - a[2]b[4] + a[3]b[1] + a[4]b[2], a[1]b[4] + a[2]b[3] - a[3]b[2] + a[4]b[1])
function _polyhedral_group(name)
    φ = (1 + √5) / 2
    g = name === :tetrahedral ? (0.0, 1.0, 0.0, 0.0) : name === :octahedral ? (√0.5, √0.5, 0.0, 0.0) :
        name === :icosahedral ? (φ / 2, 1 / 2φ, 0.5, 0.0) : throw(ArgumentError("The groups are :tetrahedral, :octahedral and :icosahedral."))
    key(a) = round.(Int, 1e6 .* a)
    elements = [(1.0, 0.0, 0.0, 0.0)]
    index = Dict(key(elements[1]) => 1)
    i = 1
    while i <= length(elements)
        for h in (g, (0.5, 0.5, 0.5, 0.5))
            p = _quaternion(elements[i], h)
            haskey(index, key(p)) || (push!(elements, p); index[key(p)] = length(elements))
        end
        i += 1
    end
    return [index[key(_quaternion(a, b))] for a in elements, b in elements], [_sixtieths(2a[1]) for a in elements]
end
function _sixtieths(trace)
    r = 60acos(clamp(trace / 2, -1, 1)) / π
    abs(r - round(r)) < 1e-4 || error("The trace $trace is not one of a finite group.")
    return round(Int, r)
end
function _generates(table, t)
    seen = falses(size(table, 1))
    seen[1], stack = true, [1]
    while !isempty(stack)
        x = pop!(stack)
        for g in t
            y = table[x, g]
            seen[y] || (seen[y] = true; push!(stack, y))
        end
    end
    return all(seen)
end

"""
    pvi_finite(group) -> Vector{PVIOrbit}

All algebraic solutions of Painlevé VI whose linear equation has the binary `:tetrahedral`, `:octahedral` or `:icosahedral` group as its monodromy group, one from each
class under Okamoto's transformations: 4, 11 and 42, with up to 72 branches. They are ordered by the number of branches.

They are enumerated from the multiplication table. Every triple of elements that generates the group is a monodromy representation, its traces decide
it, and the turns about `0` and `1` move it through a finite orbit, whose members are the branches. Triples in which one of the
four local monodromies is `±1` are left out: there the equation has one singularity less, and the solution degenerates.

    o = pvi_finite(:icosahedral)
    branching(o[42])
    S = pvi_algebraic(o[42])
"""
function pvi_finite(group::Symbol)
    table, r = _polyhedral_group(group)
    n = length(r)
    local_ones = filter(a -> !(r[a] in (0, 60)), 1:n)
    found = Dict{NTuple{7, Int}, NTuple{3, Int}}()
    for a in local_ones, b in local_ones, c in local_ones
        d = table[c, table[b, a]]
        r[d] in (0, 60) || get!(found, (r[a], r[b], r[c], r[d], r[table[a, b]], r[table[b, c]], r[table[a, c]]), (a, b, c))
    end
    filter!(((_, t),) -> _generates(table, t), found)
    # Okamoto's transformations, and the exchanges of the singularities, keep the cubic surface up to permutations and two changes of sign.
    trace(j) = 2cospi(j / 60)
    round6(x) = round(Int, 1e6x)
    seen, classes = Set{NTuple{7, Int}}(), Set{Any}()
    out = PVIOrbit[]
    setprecision(BigFloat, max(precision(BigFloat), 256)) do
        for k in sort!(collect(keys(found)))
            k in seen && continue
            o = pvi_orbit(k[1:4] .// 60, 2 .* cospi.(big.(k[5:7]) ./ 60); maxbranches = n^2)
            foreach(p -> push!(seen, (k[1:4]..., _sixtieths.(Float64.(p))...)), o.pairs)
            a, b, c, d = trace.(k[1:4])
            coefficients = (a * b + c * d, b * c + a * d, a * c + b * d)
            constant = round6(a^2 + b^2 + c^2 + d^2 + a * b * c * d)
            class = minimum(((p, s) for p in ((1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1)),
                                  s in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)))) do (p, s)
                move(x) = ntuple(i -> round6(s[i] * x[p[i]]), 3)
                (constant, move(coefficients), sort!([move(Float64.(x)) for x in o.pairs]))
            end
            class in classes || _regular_start(o) === nothing || (push!(classes, class); push!(out, o))
        end
    end
    return sort!(out; by = o -> (length(o), o.theta))
end

# The members of the orbit at which Jimbo's formula holds at 0 or at 1: the trace of that pair is neither ±2 nor one of a reducible pair
function _regular_start(o)
    a, b, c, d = o.theta
    starts = [(i, at) for i in 1:length(o) for (at, x, rs) in
        ((0, o.pairs[i][1], (a + b, a - b, c + d, c - d)), (1, o.pairs[i][2], (c + b, c - b, a + d, a - d)))
        if abs(x) < 2 - 1e-9 && all(r -> abs(x - 2cospi(big(r))) > 1e-9, rs)]
    return isempty(starts) ? nothing : starts
end

# The member i of the orbit whose expansion at 0 or 1 reaches farthest, and a state (z, (u, u′)) of it, carried away from the singularity
function _finite_state(o; digits = 55)
    starts = _regular_start(o)
    isnothing(starts) && throw(ArgumentError("Jimbo's formula holds for no member of this orbit."))
    charts = [(i, at, jimbo_chart((; o.theta, pairs = o.pairs[i]); at, bits = ceil(Int, 3.5digits))) for (i, at) in starts]
    a, b, c, d = o.theta
    e = PVI((d - 1)^2 // 2, -a^2 // 2, c^2 // 2, (1 - b^2) // 2)
    for n in 8:2:200, (i, at, chart) in charts
        t = big(2.0)^-n
        w = parent(chart.exponent)(t)
        x = chart.amplitude * exp(chart.exponent * log(w))
        isnothing(_majorant(chart, x, w / x, _critical_gap(chart), 2^12)) && continue # so that few orders are enough
        g = germ_at(chart, t)
        u, v = g.state
        z, state = at == 0 ? (t, (u, v)) : (1 - t, (1 - u, v))
        return i, e, _carry(e, z, state, digits)...
    end
    error("No expansion at 0 or 1 reaches a point.")
end
# By Taylor steps in τ towards the middle of the sheet, to where the state is moderate and clear of 0, 1 and z
function _carry(e, z, (u, v), digits)
    eq, M = ODE(incoordinate(e, Modular())), Modular()
    τ = locate(M, complex(z))
    s = (complex(u), v * speed_at(M, τ))
    N = digits + 5
    best, at = Inf, (τ, s)
    for target in (big(1.0) * im, big(0.4) + big(1.1) * im), _ in 1:400
        w = position(M, τ)
        bad = Float64(sum(x -> abs(x) + inv(abs(x)), (s[1], s[1] - 1, s[1] - w)) + abs(s[2]))
        0.6 < imag(τ) < 1.7 && bad < best && ((best, at) = (bad, (τ, s)))
        abs(target - τ) < 1e-10 && break
        scale = imag(τ) / 8
        j = jet(eq, τ, s, scale, N)
        reach = minimum(n -> (big(10.0)^-digits / (abs(j[n]) + big(10.0)^-2digits))^(big(1) / n), (N - 1, N))
        h = (target - τ) / scale
        abs(h) > reach && (h *= reach / abs(h))
        τ += h * scale
        s = (sum(n -> j[n] * h^n, 0:N), sum(n -> n * j[n] * h^(n - 1), 1:N) / scale)
    end
    isfinite(best) || error("The state could not be carried away from the singularity.")
    τ, s = at
    return position(M, τ), (s[1], s[2] / speed_at(M, τ))
end

"""
    pvi_algebraic(o::PVIOrbit; height=2, T=Float64, tol, kernel)
    pvi_algebraic(group, n; ...)

The algebraic solution of Painlevé VI with the monodromy `o`, with all of its branches, as a [`PVIBranches`](@ref). `pvi_algebraic(:icosahedral, n)` is that of
`pvi_finite(:icosahedral)[n]`. The equation is `PVI((θ∞-1)²/2, -θ₀²/2, θ₁²/2, (1-θₜ²)/2)`.

Jimbo's formula turns the character of one branch into its expansion at `0` or `1`, and everything else is continuation. So the number of
branches and their permutations, compared with those of the orbit, check the solution as a whole.

    S = pvi_algebraic(:icosahedral, 42)
    branching(S) == branching(pvi_finite(:icosahedral)[42])
"""
function pvi_algebraic(o::PVIOrbit; T::Type = Float64, kwargs...)
    return setprecision(BigFloat, max(precision(BigFloat), T === Float64 ? 256 : 320)) do
        _, e, z, state = _finite_state(o; digits = T === Float64 ? 55 : 85)
        pvi_branches(e, z, state; maxbranches = length(o) + 1, T, kwargs...)
    end
end
pvi_algebraic(group::Symbol, n::Integer; kwargs...) = pvi_algebraic(pvi_finite(group)[n]; kwargs...)
