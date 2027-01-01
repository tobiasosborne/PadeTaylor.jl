# A solution of Painlevé VI with generic parameters and generic data on its Riemann surface, sheet by sheet.
#
#     PT_CAP_THREADS=58 scripts/cap julia --gcthreads=16 --project=lib/Painleve examples/pvi_generic_surface.jl [loops] [turns] [bits]
#
# The sheets are those of `pvi_surface.jl`; the defaults are `2 3 53`, and PLAN.md has the numbers of `3 5`. No closed form is known, so the check is
# `oracles/paths.jl`, which integrates the equation in z itself, by Taylor series along paths through the same sheets. On
# every sheet it reads u along the edge of a polygon and inside it, counts the poles in the polygon by a contour integral,
# and locates some of them.
using PadeTaylor, Painleve, Printf
include("oracles/paths.jl")
using .PathOracle: PathOracle
const O = PathOracle
const M = Modular()
const parameters = (0.5 + 0.25im, -0.25 + 0.5im, 0.375 - 0.25im, 0.25 + 0.125im)
const seed = (0.4 + 0.3im, 0.75 + 0.5im, 0.25 - 0.5im) # z, u, du/dz

include("oracles/gauss.jl")

# The edge of a sheet, just inside: the sides, and arcs that cut off the cusps -1, 0 and 1
function polygon()
    V = ComplexF64[]
    near(c, r, τ) = c + 1.01r * (τ - c) / abs(τ - c) # out of the disc about c
    discs = [(complex(s, 0.25), 0.25) for s in (-1.0, 0.0, 1.0)]
    append!(discs, [(complex(s, 0.0), 0.5) for s in (-0.5, 0.5)])
    push!(V, 0.99 + 1.98im, -0.99 + 1.98im)
    for x in range(-0.99, 0.99; length=67)
        y = maximum(((c, r),) -> abs(x - real(c)) < 1.01r ? imag(c) + sqrt((1.01r)^2 - (x - real(c))^2) : 0.0, discs)
        push!(V, complex(x, y))
    end
    return push!(V, V[1])
end
# The winding number of the polygon about τ
winding(V, τ) = round(Int, sum(angle((V[i+1] - τ) / (V[i] - τ)) for i in 1:(length(V)-1)) / 2π)

pair(u) = (u, one(u))
function check(A, e, start, V, points, T)
    d = h = pd = ph = 0.0
    reads = 0
    function read(p)
        τ = Complex{T}(p.τ)
        O.inside(p, big(τ)) && τ in A || return
        x = Float64(chordal(homogeneous(A, τ), pair(first(O.state(p, big(τ))))))
        d, h, reads = max(d, x), max(h, x / Float64(chordal_error_at(A, τ))), reads + 1
        return
    end
    found = filter(f -> winding(V, ComplexF64(f.location)) == 1, poles(A; tasks=1))
    p = O.walk(e, start, big(V[1]))
    first_place = p
    s = zero(big(V[1]))
    for i in 1:(length(V)-1)
        x, p = O.integral(e, p, big(V[i]), big(V[i+1]); points)
        s += x
        read(p)
    end
    own = Float64(chordal(pair(first(O.state(p, big(V[end])))), pair(first(O.state(first_place, big(V[1]))))))
    some = found[unique(round.(Int, range(1, length(found); length=min(6, length(found)))))]
    path = typeof(p)[]
    for f in some
        τ = big(f.location)
        q = O.walk(e, p, τ + imag(τ) / 50; path)
        x = Float64(abs(O.pole(e, q, τ, min(Float64(imag(τ)) / 50, 0.3minimum(g -> g === f ? Inf : Float64(abs(g.location - f.location)), found; init=Inf))) - τ))
        pd, ph = max(pd, x), max(ph, x / Float64(f.error))
    end
    O.walk(e, p, big(0.1 + 1.1im); path)
    foreach(read, path)
    ds = defects(A)
    return (; d, h, pd, ph, reads, own, count=ComplexF64(s), poles=length(found), some=length(some), charts=length(A),
        overlaps=length(ds), worst=maximum(x -> Float64(x.defect / x.error), ds))
end

function main(loops=2, turns=3, bits=53)
    T = bits == 53 ? Float64 : BigFloat
    setprecision(BigFloat, bits == 53 ? 128 : bits + 64) do
        about(w) = SheetWord(repeat(w, turns))
        words = [Painleve._words(loops); map(about, [[1], [-1], [2], [-2], [1, 2], [-2, -1]])]
        equation, data = PVI(big.(parameters)...), big.(seed)
        pvi_surface(equation, data[1], data[2:3]; turns=0, T) # compile
        t = @elapsed S = pvi_surface(equation, data[1], data[2:3]; words, T)
        @printf("Painlevé VI with parameters %s, %s: %d sheets with %d charts in %.1f s on %d threads\n", join(parameters, ", "), T,
            length(S), sum(length, values(S.sheets)), t, Threads.nthreads())
        flush(stdout)
        e, V, points = O.Equation{6}(big.(complex.(parameters))), polygon(), gauss(20)
        s = @elapsed begin
            τ = locate(M, data[1])
            places = Dict(SheetWord() => Threads.@spawn O.place(e, τ, data[2], data[3]))
            ws = sort!(collect(keys(S.sheets)); by=w -> (length(w.letters), w.letters))
            for w in ws
                isempty(w.letters) && continue
                k, before = last(w.letters), places[SheetWord(w.letters[1:(end-1)])]
                places[w] = Threads.@spawn begin
                    side = Painleve._side(k, 2.0)
                    b = turn(M, big(ComplexF64(side[end÷2])), (k,))
                    p = O.walk(e, fetch(before), b)
                    O.cross(O.place(e, b, O.state(p, b)...), k)
                end
            end
            rows = fetch.([Threads.@spawn(check(S.sheets[w], e, fetch(places[w]), V, points, T)) for w in ws])
        end
        println("  loops  sheets  charts  poles  by the contour integral  located  position error  true/stated  reads  error on the sphere  true/stated")
        for n in unique(length(w.letters) for w in ws)
            q = rows[findall(w -> length(w.letters) == n, ws)]
            @printf("  %5d  %6d  %6d  %5d  %23.9f  %7d  %14.1e  %11.2f  %5d  %19.1e  %11.2f\n", n, length(q), sum(r -> r.charts, q), sum(r -> r.poles, q),
                real(sum(r -> r.count, q)), sum(r -> r.some, q), maximum(r -> r.pd, q), maximum(r -> r.ph, q), sum(r -> r.reads, q),
                maximum(r -> r.d, q), maximum(r -> r.h, q))
        end
        @printf("  %d poles, and the contour integral differs from their number on %d sheets, elsewhere by at most %.0e\n", sum(r -> r.poles, rows),
            count(r -> abs(r.count - r.poles) > 0.1, rows), maximum(r -> abs(r.count - round(real(r.count))), rows))
        @printf("  %d overlaps of charts, largest defect/stated %.2f\n", sum(r -> r.overlaps, rows), maximum(r -> r.worst, rows))
        m = seams(S)
        @printf("  %d points on the sides between sheets, largest defect %.1e, defect/stated at most %.2f\n", length(m),
            maximum(x -> x.defect, m), maximum(x -> x.defect / x.error, m))
        @printf("  around the polygon the oracle comes back to its value to %.0e (%.0f s)\n", maximum(r -> r.own, rows), s)
    end
end
abspath(PROGRAM_FILE) == @__FILE__() && main(parse.(Int, ARGS)...)
