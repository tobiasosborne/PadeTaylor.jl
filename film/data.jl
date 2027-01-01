# What the film shows, computed by the package, as files for film/film.js.
#
#     PT_CAP_THREADS=58 scripts/cap julia --project=. film/data.jl plane [half width]    # three minutes
#     scripts/cap julia --project=. film/data.jl pole                                    # the rest, half a minute
#
# film/data/solver.json    a Dormand–Prince 5(4) integrator with step control, run along the real axis into the first pole
# film/data/taylor.json    the jet of the same solution at 0
# film/data/chart.bin      the chart that the package makes from that jet, in the format of plane.bin
# film/data/plane.bin      the tritronquée on 600 × 600: every chart in the order in which it was computed, in Float32
# film/data/plane.json     the counts
# film/data/poles.bin      its poles, Float32 (re, im)
using PadeTaylor, Printf
using PadeTaylor: Model, AsymptoticSum, homogeneous
const WHAT = length(ARGS) > 0 ? ARGS[1] : error("plane or pole")
const HALF = WHAT == "pole" ? 4.0 : length(ARGS) > 1 ? parse(Float64, ARGS[2]) : 300.0
const OUT = mkpath(joinpath(@__DIR__, "data"))

equation = ODE((z, u, p) -> 6u^2 - z; order=2)
condition = Asymptotic(equation, -1 / sqrt(6), 1 // 2)
A = Atlas(condition; tol=1e-13, kernel=PadeKernel(24, 24))
t = @elapsed report = cover!(A, Box(-HALF, HALF, -HALF, HALF); maxcharts=10^7)
tp = @elapsed ps = filter(p -> p.location in Box(-HALF, HALF, -HALF, HALF), poles(A))
@printf("%s: %d charts in %.1f s, %d poles in %.1f s\n", report.reason, length(A), t, length(ps), tp)

function charts(A)
    v, place = Float32[length(A.index.discs)], Dict(id => k for (k, id) in enumerate(A.ids))
    for (k, d) in enumerate(A.index.discs)
        a = A[A.ids[k]].approximant
        if a isa AsymptoticSum
            append!(v, (real(d.center), imag(d.center), d.radius, a.maker.a, a.maker.b, a.maker.q, a.order, -1, 0, 0))
            foreach(x -> push!(v, real(x), imag(x)), view(a.coefficients, 1:(a.order + 1)))
        else
            append!(v, (real(d.center), imag(d.center), d.radius, real(a.centre), imag(a.centre), a.scale, a.m, a.n,
                real(a.centre) - Float32(real(a.centre)), imag(a.centre) - Float32(imag(a.centre))))
            for c in (view(a.p, 1:(a.m + 1)), view(a.q, 1:(a.n + 1))), x in c
                push!(v, real(x), imag(x))
            end
        end
    end
    parent(c) = hasproperty(c.provenance, :parent) ? get(place, c.provenance.parent, 0) : 0
    return v, [parent(A[id]) - 1 for id in A.ids], count(id -> A[id].approximant isa AsymptoticSum, A.ids)
end
if WHAT == "plane"
    v, parents, series = charts(A)
    write(joinpath(OUT, "plane.bin"), v)
    write(joinpath(OUT, "poles.bin"), Float32[x for p in ps for x in reim(p.location)])
    open(joinpath(OUT, "plane.json"), "w") do io
        @printf(io, "{\"half\":%g,\"charts\":%d,\"series\":%d,\"poles\":%d,\"seconds\":%.1f,\"parents\":[%s]}", HALF, length(A.index.discs), series,
            length(ps), t, join(parents[1:min(end, 4000)], ","))
    end
    exit()
end

# ---- the solver, as rows x, u and the slope towards the pole. u, u′ at the start are read from the atlas, and then it is on its own.
const C = ((1 // 5,), (3 // 40, 9 // 40), (44 // 45, -56 // 15, 32 // 9), (19372 // 6561, -25360 // 2187, 64448 // 6561, -212 // 729),
    (9017 // 3168, -355 // 33, 46732 // 5247, 49 // 176, -5103 // 18656), (35 // 384, 0, 500 // 1113, 125 // 192, -2187 // 6784, 11 // 84))
const N5 = (0, 1 // 5, 3 // 10, 4 // 5, 8 // 9, 1, 1)
const E5 = (71 // 57600, 0, -71 // 16695, 71 // 1920, -17253 // 339200, 22 // 525, -1 // 40)
function dopri(f, x, y, direction; rtol, atol, h=0.1, maxsteps=100_000)
    steps = [(x, y...)]
    for _ in 1:maxsteps
        k = [f(x, y)]
        for s in 1:6
            push!(k, f(x + direction * h * Float64(N5[s + 1]), y .+ (direction * h) .* reduce((a, b) -> a .+ b, Float64(C[s][j]) .* k[j] for j in 1:s)))
        end
        new = y .+ (direction * h) .* reduce((a, b) -> a .+ b, Float64(C[6][j]) .* k[j] for j in 1:6)
        e = h .* reduce((a, b) -> a .+ b, Float64(E5[j]) .* k[j] for j in 1:7)
        err = maximum(abs.(e) ./ (atol .+ rtol .* max.(abs.(y), abs.(new))))
        err = isfinite(err) ? err : 1e10
        if err <= 1
            x == x + direction * h && return steps, "the step is below the spacing of Float64"
            x, y = x + direction * h, new
            push!(steps, (x, y...))
        end
        h *= clamp(0.9 * err^(-1 / 5), 0.2, 5.0)
    end
    return steps, "too many steps"
end
first_pole = real(argmax(p -> real(p.location), ps).location)
derivative(z) = (h = 1e-5; real(A(z + h) - A(z - h)) / 2h)
open(joinpath(OUT, "solver.json"), "w") do io
    print(io, "{\"pole\":", first_pole, ",\"runs\":[")
    for (n, (start, rtol)) in enumerate(Iterators.product((1.5, 1.0), (1e-3, 1e-4, 1e-5, 1e-6)))
        steps, why = dopri((x, y) -> (y[2], 6y[1]^2 - x), start, (real(A(complex(start))), derivative(complex(start))), -1; rtol, atol=rtol)
        @printf("solver from %g, rtol %g: %d steps, stops at %.12f (pole %.12f): %s\n", start, rtol, length(steps), steps[end][1], first_pole, why)
        n > 1 && print(io, ",")
        print(io, "{\"start\":", start, ",\"rtol\":", rtol, ",\"why\":\"", why, "\",\"steps\":[", join(("[$(s[1]),$(s[2]),$(-s[3])]" for s in steps), ","), "]}")
    end
    print(io, "]}")
end

# ---- the jet at 0 and its chart
jet = let c = zeros(Float64, 82)        # u″ = 6u² − z, by Cauchy products from u(0), u′(0)
    c[1], c[2] = real(A(0.0im)), derivative(0.0im)
    for k in 0:79
        c[k + 3] = (6sum(c[i + 1] * c[k - i + 1] for i in 0:k) - (k == 1)) / ((k + 1) * (k + 2))
    end
    c
end
open(joinpath(OUT, "taylor.json"), "w") do io
    print(io, "{\"jet\":[", join(jet, ","), "]}")
end
println("jet: ratio gives the radius ", abs(jet[79] / jet[80]) * 80 / 79, ", |pole| = ", abs(first_pole))

# the chart that the package makes from that jet
B = Atlas(equation, Germ(0.0im, ComplexF64.((jet[1], jet[2]))); tol=1e-6, kernel=PadeKernel(24, 24))
write(joinpath(OUT, "chart.bin"), vcat(Float32[1], first(charts(B))[2:end]))
@printf("the chart about 0: read radius %.3f, its pole at %.13f\n", B.index.discs[1].radius, real(first(poles(B)).location))
