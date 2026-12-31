# Targets E1 and E5: an atlas of Weierstrass' ℘, u″ = 6u², over a box full of double poles, read against
# the closed form by lattice reduction.
#
#     PT_CAP_THREADS=32 scripts/cap julia --gcthreads=16 --project=. examples/weierstrass_atlas.jl [half width] [bits] [degree] [tolerance]
#
# With g₂ = 0 and g₃ = 2 the 60 × 60 box holds 563 poles. The default runs the box of half width 8, then 30.
# Others: `402 53 24` holds over 100,000 poles (12 GB), and `30 256 56 1e-61` is the 60 × 60 box in 256 bits.
# Where one task takes less than a few minutes, the atlas is built with one task and again with all threads.
using PadeTaylor, Printf, SpecialFunctions

# u(z) = ℘(z - shift; 0, g₃), where g₃ and the shift are those of the germ after rounding. So the seed has no error.
struct Closed
    period::BigFloat
    laurent::Vector{BigFloat}
    shift::Complex{BigFloat}
end
function laurent(g₃, L)
    c = zeros(BigFloat, L)
    c[1] = g₃ / 28
    for i in 2:L
        c[i] = 6sum(c[j] * c[i - j] for j in 1:(i - 1)) / ((6i - 2) * (6i - 3) - 12)
    end
    return c
end
function lattice_reduce(p, z)
    τ = cispi(big(1) / 3)
    b = imag(z) / (p * imag(τ))
    a = real(z) / p - b * real(τ)
    return argmin(abs, z - p * (round(a) + i + (round(b) + j) * τ) for i in -1:1, j in -1:1)
end
# ℘ and ℘′ at a point of the central cell
function central(c, y)
    t, f, g = y^6, zero(y), zero(y)
    for i in length(c):-1:1
        f, g = t * (f + c[i]), t * (g + (6i - 2) * c[i])
    end
    return (1 + f) / y^2, (g - 2) / y^3
end
(w::Closed)(z) = first(central(w.laurent, lattice_reduce(w.period, big(z) - w.shift)))
pole_error(w::Closed, z) = abs(lattice_reduce(w.period, big(z) - w.shift))
function Closed(z, state)
    u, v = big.(state)
    g₃ = 4u^3 - v^2
    L = ceil(Int, precision(BigFloat) / 6 / log2(1.7)) + 5 # |y| ≤ period/√3 in the central cell
    # A real lattice needs a real g₃: rescale the argument, ℘(z; g₃) = λ²℘(λz; 1) with λ⁶ = g₃.
    imag(g₃) == 0 || error("Start from a real germ.")
    c = laurent(real(g₃), L)
    period = gamma(big(1) / 3)^3 / (2big(π)) / real(g₃)^(big(1) / 6)
    y = complex(big(z))
    for _ in 1:12
        p, q = central(c, y)
        y -= (p - u) / q
    end
    abs(central(c, y)[2] - v) < sqrt(eps(BigFloat)) || error("Wrong branch.")
    return Closed(period, c, big(z) - y)
end
function poles_in(w::Closed, L)
    p, z₀, τ = Float64(w.period), ComplexF64(w.shift), cispi(1 / 3)
    n = ceil(Int, 2L / p) + 2
    return count(z -> abs(real(z)) <= L && abs(imag(z)) <= L, z₀ + p * (a + b * τ) for a in -2n:2n, b in -n:n)
end

function run(L, T; degree, tol, samples=2000, single=T == Float64 ? L <= 60 : L <= 3)
    # Any real point will do. Round ℘ and ℘′ there and take the solution through the rounded values.
    z₀ = T(1.36)
    rough = central(laurent(big(2), 100), complex(big(z₀)))
    seed = Germ(complex(z₀), Complex{T}.(rough))
    w = Closed(z₀, seed.state)
    # A long lineage adds up the errors of many germs.
    germ_tol = L > 100 ? T(tol) / 10^7 : T(tol) / 1000
    start() = Atlas(ODE((z, u, p) -> 6u^2; order=2), seed; tol=T(tol), germ_tol, kernel=PadeKernel(degree, degree))
    box(L) = Box(-T(L), T(L), -T(L), T(L))
    B = start()
    cover!(B, box(2); maxcharts=20) # compile
    poles(B), defects(B), read(B, [seed.z])
    A = start()
    GC.gc()
    t = @elapsed report = cover!(A, box(L); maxcharts=10^7)
    tp = @elapsed ps = poles(A)
    inside(z) = abs(real(z)) <= L && abs(imag(z)) <= L
    n = poles_in(w, L)
    @printf("\n℘ on %g × %g, %s, Padé [%d/%d], tol %.0e\n", 2L, 2L, T, degree, degree, tol)
    @printf("  %s with %d charts in %.1f s, poles in %.1f s\n", report.reason, length(A), t, tp)
    @printf("  %d charts were built and not used; %d threads\n", report.rejected, Threads.nthreads())
    if single
        B = start()
        t₁ = @elapsed cover!(B, box(L); maxcharts=10^7, tasks=1)
        p₁ = @elapsed qs = poles(B; tasks=1)
        same = [c.domain for c in A] == [c.domain for c in B] && [p.location for p in ps] == [p.location for p in qs]
        @printf("  one task: %d charts in %.1f s, poles in %.1f s; %.1f and %.1f times slower; same atlas and poles: %s\n",
            length(B), t₁, p₁, t₁ / t, p₁ / tp, same)
    end
    q = filter(p -> inside(p.location), ps)
    flush(stdout)
    @printf("  poles in the box: %d of %d, %.1f charts per pole\n", length(q), n, length(A) / n)
    e = [Float64(pole_error(w, p.location)) for p in q]
    stated = [Float64(p.error) for p in q]
    @printf("  pole position: largest error %.1e, median %.1e; true/stated at most %.2f\n", maximum(e),
        sort(e)[end ÷ 2], maximum(e ./ stated))
    # A low-discrepancy sequence in the box
    zs = [complex(T(L * (2mod(k * 0.7548776662466927, 1) - 1)), T(L * (2mod(k * 0.5698402909980532, 1) - 1))) for k in 1:samples]
    filter!(z -> z in A, zs)
    truth = fetch.([Threads.@spawn(w(z)) for z in zs])
    d = [Float64(chordal(big.(homogeneous(A, z)), u)) for (z, u) in zip(zs, truth)]
    r = sort(d ./ Float64.(chordal_error_at.(Ref(A), zs)))
    @printf("  reads on the sphere: largest error %.1e, median %.1e\n", maximum(d), sort(d)[end ÷ 2])
    @printf("  true/stated error: largest %.2f, median %.2f, 1%% quantile %.3f\n", r[end], r[end ÷ 2], r[max(1, end ÷ 100)])
    radii = fetch.([Threads.@spawn(Float64(pole_radius(A, p; tol=10T(tol)))) for p in ps])
    places = [ComplexF64(p.location) for p in ps]
    far = [all(k -> abs(ComplexF64(z) - places[k]) > radii[k], eachindex(places)) for z in zs]
    absolute = [Float64(abs(A(z) - u)) for (z, u, f) in zip(zs, truth, far) if f]
    @printf("  absolute reads outside the pole discs (radius %.2f to %.2f, %d%% of the reads): largest error %.1e\n",
        minimum(radii), maximum(radii), round(Int, 100count(far) / length(zs)), maximum(absolute))
    if T == Float64
        many = [complex(L * (2rand() - 1), L * (2rand() - 1)) for _ in 1:10^7]
        tr = @elapsed read(A, many)
        side = range(-L, L; length=3163)
        grid = [complex(x, y) for x in side, y in side]
        tg = @elapsed read(A, grid)
        @printf("  ten million reads in %.2f s at random points, %.2f s on a grid\n", tr, tg)
    end
    ds = defects(A)
    k = argmax(d -> Float64(d.defect / d.error), ds)
    @printf("  %d overlaps: largest defect %.1e, largest defect/stated %.2f, %d above 1\n", length(ds),
        maximum(d -> Float64(d.defect), ds), k.defect / k.error, count(d -> !d.matches, ds))
    return A, w
end

function main(args)
    bits = length(args) > 1 ? parse(Int, args[2]) : 53
    degree = length(args) > 2 ? parse(Int, args[3]) : 20
    tol = length(args) > 3 ? parse(Float64, args[4]) : 1e-13
    T = bits == 53 ? Float64 : BigFloat
    setprecision(BigFloat, max(256, bits + 64)) do
        for L in (isempty(args) ? (8.0, 30.0) : (parse(Float64, args[1]),))
            run(L, T; degree, tol)
        end
    end
    return
end
abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
