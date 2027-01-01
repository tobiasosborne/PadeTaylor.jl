# Solutions of Painlevé III and V with generic parameters and generic data, on their Riemann surfaces over the z-plane
# without 0. In ζ = log z the surface is a strip for every turn, and the solution is meromorphic in the whole plane.
#
#     PT_CAP_THREADS=58 scripts/cap julia --gcthreads=16 --project=lib/Painleve examples/piii_pv_surface.jl [X] [turns] [bits]
#
# covers exp(-1) ≤ |z| ≤ exp(X) on `turns` turns about 0. The defaults are `4.5 4 53`. No closed form has free parameters here,
# so the check is `oracles/paths.jl`, an integrator that shares no code with the engine: Taylor series along paths that
# keep away from the poles. It goes out along rays at all heights and then across their ends, which gives
#   - u at many points of every sheet, and the positions of some of the poles,
#   - the number of poles in the box, from a contour integral along its edge,
#   - its own error, where two neighbouring rays meet.
using PadeTaylor, Painleve, Printf
include("oracles/paths.jl")
using .PathOracle: PathOracle
const O = PathOracle

const parameters = Dict(3 => (0.25 + 0.5im, -0.75 + 0.125im, 0.75 + 0.5im, -1 + 0.25im), 5 => (0.5 + 0.125im, -0.25 + 0.25im, 0.625 - 0.375im, -0.5 + 0.25im))
const seed = (0.125 + 0.25im, (0.75 + 0.5im, 0.25 - 0.375im))

# Gauss–Legendre on [0, 1]
function gauss(n)
    x, w = zeros(n), zeros(n)
    for k in 1:n
        t = cos(pi * (k - 0.25) / (n + 0.5))
        d = 1.0
        for _ in 1:50
            a, b = 1.0, t
            for j in 2:n
                a, b = b, ((2j - 1) * t * b - (j - 1) * a) / j
            end
            d = n * (t * b - a) / (t^2 - 1)
            t -= b / d
        end
        x[k], w[k] = (1 + t) / 2, 1 / ((1 - t^2) * d^2)
    end
    return x, w
end

pair(u) = (u, one(u))
function against(A, n, ζ) # a read and its stated error against the oracle
    d = Float64(chordal(homogeneous(A, ζ), pair(first(O.state(n, big(ζ))))))
    return d, d / Float64(chordal_error_at(A, ζ))
end

function check(A, N, X, turns, T, rays)
    e = O.Equation{N}(big.(complex.(parameters[N])))
    Y = Float64(π * turns)
    ys = range(-Y, Y; length=rays)
    points = gauss(20)
    start = O.node(e, big(seed[1]), big.(seed[2])...)
    # The left edge, up and down from the middle
    left = O.walk(e, start, complex(big(-1.0), big(ys[cld(rays, 2)])))
    function spine(js)
        out, s, n, a = typeof(left)[], zero(big(seed[1])), left, complex(big(-1.0), big(ys[cld(rays, 2)]))
        for j in js
            b = complex(big(-1.0), big(ys[j]))
            i, n = O.integral(e, n, a, b; points)
            s, a = s + i, b
            push!(out, n)
        end
        return out, s
    end
    up = Threads.@spawn spine(cld(rays, 2):rays)
    down, s1 = spine(cld(rays, 2):-1:1)
    upper, s2 = fetch(up)
    starts = [reverse(down); upper[2:end]]
    found = poles(A)
    P = [f for f in found if -1 <= real(f.location) <= X && abs(imag(f.location)) <= Y]
    # The rays
    ends = map(1:rays) do j
        Threads.@spawn begin
            a, b = complex(big(-1.0), big(ys[j])), complex(big(Float64(X)), big(ys[j]))
            path = [starts[j]]
            n = O.walk(e, starts[j], b; path)
            d = h = pd = ph = 0.0
            for (k, m) in enumerate(path)
                ζ = Complex{T}(m.ζ) + T(0.9 * m.reach) * Complex{T}(cis(2.4k))
                -1 <= real(ζ) <= X && abs(imag(ζ)) <= Y || continue
                abs(big(ζ) - m.ζ) <= m.reach || continue
                x, y = against(A, m, ζ)
                d, h = max(d, x), max(h, y)
            end
            some = path[range(1, length(path); step=max(1, length(path) ÷ 4))]
            for m in some
                f = P[argmin([Float64(abs(f.location - m.ζ)) for f in P])]
                x = O.pole(e, m, big(f.location), m.reach / 2)
                q = Float64(abs(x - f.location))
                pd, ph = max(pd, q), max(ph, q / Float64(f.error))
            end
            # Along the edges of the box the integral as well
            i = j in (1, rays) ? first(O.integral(e, starts[j], a, b; points)) : zero(a)
            (; n, d, h, pd, ph, i, reads=length(path), some=length(some))
        end
    end
    rs = fetch.(ends)
    edge = map(1:(rays-1)) do j
        Threads.@spawn begin
            b = complex(big(Float64(X)), big(ys[j+1]))
            i, n = O.integral(e, rs[j].n, complex(big(Float64(X)), big(ys[j])), b; points)
            i, Float64(chordal(pair(first(O.state(n, b))), pair(first(O.state(rs[j+1].n, b)))))
        end
    end
    es = fetch.(edge)
    total = rs[1].i + sum(first, es) - rs[end].i - s2 + s1
    return (; d=maximum(r -> r.d, rs), h=maximum(r -> r.h, rs), pd=maximum(r -> r.pd, rs), ph=maximum(r -> r.ph, rs),
        reads=sum(r -> r.reads, rs), some=sum(r -> r.some, rs), own=maximum(last, es), count=ComplexF64(total), poles=length(P))
end

function main(X=4.5, turns=4, bits=53)
    T = bits == 53 ? Float64 : BigFloat
    X = T(X)
    setprecision(BigFloat, bits == 53 ? 128 : bits + 64) do
        for N in (3, 5)
            q = incoordinate((N == 3 ? PIII : PV)(Complex{T}.(parameters[N])...), Exponential())
            function grow(X, turns)
                A = Atlas(ODE(q), Germ(Complex{T}(seed[1]), Complex{T}.(seed[2])); scale=one(T),
                    (bits == 53 ? (; kernel=PadeKernel(20, 20), tol=1e-12, germ_tol=1e-23) :
                     (; kernel=PadeKernel(44, 44), tol=T(10)^-50, germ_tol=T(10)^-60))...)
                # a little more than the box of the check
                Y = T(nextfloat(Float64(π * turns)))
                r = cover!(A, Box(-one(T), X, -Y, Y); maxcharts=10^6)
                iscovered(r) || error("Growth stopped: $r")
                return A
            end
            grow(zero(T), 1) # compile
            t = @elapsed A = grow(X, turns)
            @printf("Painlevé %s with parameters %s, %s: %d turns, |z| up to %.0f: %d charts in %.1f s on %d threads\n", N == 3 ? "III" : "V",
                join(parameters[N], ", "), T, turns, exp(Float64(X)), length(A), t, Threads.nthreads())
            flush(stdout)
            ds = defects(A)
            @printf("  %d overlaps of charts, largest defect/stated %.2f\n", length(ds), maximum(x -> Float64(x.defect / x.error), ds))
            flush(stdout)
            s = @elapsed c = check(A, N, Float64(X), turns, T, 16turns + 1)
            @printf("  %d poles; the contour integral of the oracle gives %.9f %+.0ei\n", c.poles, real(c.count), imag(c.count))
            @printf("  %d reads, error on the sphere at most %.1e, true/stated %.2f\n", c.reads, c.d, c.h)
            @printf("  %d poles located by the oracle as well, error of the position at most %.1e, true/stated %.2f\n", c.some, c.pd, c.ph)
            @printf("  two paths of the oracle differ by at most %.0e (%.0f s)\n", c.own, s)
            flush(stdout)
        end
    end
end
abspath(PROGRAM_FILE) == @__FILE__() && main((x -> isinteger(x) ? Int(x) : x).(parse.(Float64, ARGS))...)
