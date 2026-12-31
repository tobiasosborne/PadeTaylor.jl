# Target L4: the pole fields of the classical solutions of P II to P VI, grown as atlases from one germ and
# checked against Hankel determinants of Airy, Bessel, parabolic cylinder, Kummer and Gauss functions.
#
#     scripts/cap julia -t 6 --project=lib/Painleve examples/painleve_classical_atlas.jl [case numbers]
#
# The parameters are generic complex numbers, so these solutions have no symmetry. P III, P V and P VI are
# solved in the coordinate ζ that opens their fixed singularities.
using PadeTaylor, Painleve, Printf

twofold(z) = Complex(Twofold(real(z)), Twofold(imag(z)))
points(b, n) = [complex(b.x0 + (b.x1 - b.x0) * mod(k * 0.7548776662466927, 1), b.y0 + (b.y1 - b.y0) * mod(k * 0.5698402909980532, 1)) for k in 1:n]

function verify(name, solution, box; z₀=0.3 + 0.2im, tol=1e-13, germ_tol=1e-23, kernel=PadeKernel(20, 20), reads=300)
    exact = taupoles(solution, box)
    # The germ is rounded to 32 digits, since neighbouring solutions leave it.
    seed = Germ(z₀, twofold.(derivatives(solution, z₀, Val(2))))
    A = Atlas(ODE(equation(solution)), seed; kernel, tol, germ_tol, scale=1.0)
    t = @elapsed report = cover!(A, box; maxcharts=4000)
    found = filter(p -> p.location in box, poles(A))
    nearest = [argmin(j -> abs(p.location - exact[j].location), eachindex(exact)) for p in found]
    e = [Float64(abs(p.location - exact[j].location)) for (p, j) in zip(found, nearest)]
    honest = count(((p, x),) -> x > p.error, zip(found, e))
    absent = length(exact) - length(unique(nearest[e .< 1e-6]))
    zs = filter(in(A), points(box, reads))
    values = fetch.([Threads.@spawn(solution(z)) for z in zs])
    d = [Float64(chordal(big.(homogeneous(A, z)), (u, one(u)))) for (z, u) in zip(zs, values)]
    r = maximum(d ./ chordal_error_at.(Ref(A), zs))
    ds = defects(A)
    @printf("%-26s %s, %4d charts, %5.1f s | poles %d of %d, extra %d | position error %.1e, above its estimate %d | reads %.1e, true/stated %.2f | %d defects, %d above 1\n",
        name, report.reason, length(A), t, length(exact) - absent, length(exact), length(found) - length(exact) + absent,
        maximum(e; init=0.0), honest, maximum(d), r, length(ds), count(d -> !d.matches, ds))
    return report.covered && absent == 0 && length(found) == length(exact) && maximum(e) < 1e-12
end

const a, b, c = 0.37 + 0.21im, 0.52 - 0.33im, 0.44 - 0.27im
const combination = (1, 0.6 + 0.8im)
# The last entry says which n to run. At n = 3 the reference for P IV and P VI takes minutes, and
# `taupoles` misses one zero of P III.
const CLASSICAL = (
    ("P II, Airy", n -> airy_solution(n + 1; combination), Box(-6, 6, -6, 6), 1:3),
    ("P III, Bessel", n -> bessel_solution(n, a; combination), Box(-1, 2, -3, 3), 1:2),
    ("P IV, parabolic cylinder", n -> paraboliccylinder_solution(n, a; combination), Box(-3, 3, -3, 3), 1:2),
    ("P V, Kummer", n -> kummer_solution(n, a, b; combination), Box(-1, 2, -3, 3), 1:3),
    ("P VI, Gauss", n -> gauss_solution(n, a + im, c, b; combination, coordinate=Logistic()), Box(-3, 3, -2.5, 2.5), 1:2),
)
function main(args)
    ok = [verify("$name, n = $n", s(n), box) for (i, (name, s, box, orders)) in pairs(CLASSICAL) if isempty(args) || string(i) in args for n in orders]
    all(ok) || error("Some pole fields are incomplete.")
    return
end
abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
