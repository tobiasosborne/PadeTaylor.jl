# The general solution of Painlevé VI on its Riemann surface, for (α, β, γ, δ) = (0, 0, 0, 1/2), checked against Picard's
# closed form u = (℘(a + bτ) - e₂)/(e₁ - e₂) with complex a and b, z = λ(τ).
#
#     PT_CAP_THREADS=58 scripts/cap julia --gcthreads=16 --project=lib/Painleve examples/pvi_surface.jl [loops] [turns] [bits]
#
# The sheets are those of all words of at most `loops` turns about 0 and 1, and of `turns` turns either way about each of 0, 1
# and ∞. The defaults are `3 5 53`. The engine gets u and u′ at z = 0.4 + 0.3i, the parameters, and nothing else.
using PadeTaylor, Painleve, Printf
include("oracles/picard.jl")
using .PicardOracle: PicardOracle, Picard

const M = Modular()
matrix(w) = foldl((A, k) -> A * (abs(k) == 1 ? BigInt[1 2sign(k); 0 1] : BigInt[1 0; -2sign(k) 1]), w.letters; init=BigInt[1 0; 0 1])
inside(τ) = abs(real(τ)) <= 1 && abs(τ - 0.5) >= 0.5 && abs(τ + 0.5) >= 0.5 && all(t -> imag(t) <= 2, (τ, -1 / τ, -1 / (τ - 1), -1 / (τ + 1)))
function samples(n)
    out = ComplexF64[]
    k = 0
    while length(out) < n
        k += 1
        τ = complex(2mod(k * 0.7548776662466927, 1) - 1, 0.2 + 1.8mod(k * 0.5698402909980532, 1))
        inside(τ) && push!(out, τ)
    end
    return out
end

function check(S, p, w, τs)
    A = S.sheets[w]
    d = e = 0.0
    for τ in τs
        t = turn(M, big(τ), w.letters) # the point of the upper half-plane itself
        x = Float64(chordal(big.(homogeneous(A, τ)), PicardOracle.pair(p, t)))
        d, e = max(d, x), max(e, x / Float64(chordal_error_at(A, τ)))
    end
    # The poles of the sheet
    q = PicardOracle.carried(p, matrix(w))
    exact = filter(inside, PicardOracle.poles(q, -1.0, 1.0, 0.2, 2.0))
    found = poles(A; tasks=1)
    near = [argmin(f -> abs(f.location - x), found) for x in exact]
    pe = [Float64(abs(f.location - x)) for (f, x) in zip(near, exact)]
    spurious = count(f -> inside(f.location) && !any(x -> abs(f.location - x) < 1e-8, exact), found)
    ds = defects(A)
    return (; loops=length(w.letters), d, e, poles=length(exact), missed=count(>(1e-8), pe), spurious, position=maximum(pe; init=0.0),
        honest=maximum(((f, x),) -> Float64(x / f.error), zip(near, pe); init=0.0), overlaps=length(ds),
        worst=maximum(x -> Float64(x.defect / x.error), ds), charts=length(A))
end

function main(loops=3, turns=5, bits=53)
    T = bits == 53 ? Float64 : BigFloat
    setprecision(BigFloat, max(bits, 256)) do
        p = Picard(big"0.37" + big"0.21" * im, big"0.23" - big"0.34" * im)
        z = big"0.4" + big"0.3" * im
        u, v = PicardOracle.state(p, locate(M, z))
        state = (u, v / speed_at(M, locate(M, z)))
        about(w) = [SheetWord(repeat(w, turns))]
        words = [Painleve._words(loops); reduce(vcat, map(about, ([1], [-1], [2], [-2], [1, 2], [-2, -1])))]
        equation = PVI(0, 0, 0, 1 // 2)
        pvi_surface(equation, z, state; turns=0, T) # compile
        t = @elapsed S = pvi_surface(equation, z, state; words, T)
        charts = sum(length, values(S.sheets))
        @printf("Painlevé VI(0, 0, 0, 1/2), %s: %d sheets with %d charts in %.1f s on %d threads\n", T, length(S), charts, t, Threads.nthreads())
        flush(stdout)
        ws = sort!(collect(keys(S.sheets)); by=w -> (length(w.letters), w.letters))
        τs = samples(max(20, 4000 ÷ length(ws)))
        rows = fetch.([Threads.@spawn(check(S, p, w, τs)) for w in ws])
        println("  loops  sheets  charts  poles  missed  spurious  position error  true/stated  reads on the sphere  true/stated")
        for n in unique(r.loops for r in rows)
            q = filter(r -> r.loops == n, rows)
            @printf("  %5d  %6d  %6d  %5d  %6d  %8d  %14.1e  %11.2f  %19.1e  %11.2f\n", n, length(q), sum(r -> r.charts, q),
                sum(r -> r.poles, q), sum(r -> r.missed, q), sum(r -> r.spurious, q), maximum(r -> r.position, q),
                maximum(r -> r.honest, q), maximum(r -> r.d, q), maximum(r -> r.e, q))
        end
        @printf("  in all %d double poles, %d missed; %d overlaps of charts, largest defect/stated %.2f\n", sum(r -> r.poles, rows),
            sum(r -> r.missed, rows), sum(r -> r.overlaps, rows), maximum(r -> r.worst, rows))
        s = seams(S)
        @printf("  %d points on the sides between sheets, largest defect %.1e, defect/stated at most %.2f\n", length(s),
            maximum(x -> x.defect, s), maximum(x -> x.defect / x.error, s))
        println("  u at z = 1/2 + i/5 after turns about 0, from the surface and from ℘")
        x = Complex{T}(big"0.5", big"0.2")
        for k in (0, 1, turns)
            w = SheetWord(fill(1, k))
            exact = PicardOracle.value(p, turn(M, locate(M, big(x)), w.letters))
            @printf("  %3d turns  %s  %.1e\n", k, string(round(ComplexF64(S(x; sheet=w)); digits=13)), Float64(abs(S(x; sheet=w) - exact)))
        end
    end
end
abspath(PROGRAM_FILE) == @__FILE__() && main(parse.(Int, ARGS)...)
