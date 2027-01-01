# The zeros of a solution, and the points where it takes any other value, from an atlas: `zeros(A)` and `zeros(A; value)`, beside `poles(A)`.
#
#     PT_CAP_THREADS=12 scripts/cap julia --project=lib/Painleve examples/zeros.jl
#
# - ℘ with g₂ = 0: its zeros are the centres of the triangles of the lattice, and it takes the value e = (g₃/4)^(1/3) twice at half a period.
# - Rational solutions of P II and P IV: the zeros and the a-points are roots of exact polynomials, isolated by FLINT.
# - The tritronquée of P I and a tronquée of P II: the number of zeros by the argument principle. A Taylor integrator written out below, which
#   shares no code with the engine, goes once around the box. The change of log(u - a) is 2πi (zeros - poles), a double pole of P I counted twice, and the integral of a function with the
#   residue 1 at every pole is 2πi times the number of poles.
using PadeTaylor, Painleve, Printf
import Nemo

# Found and exact points, where a multiple one is in the second list as often as its multiplicity says: is each in one the only partner of one in the other, and what is the largest distance, and that over the stated error?
function match(found, exact, box)
    d = e = 0.0
    left = collect(exact)
    for f in found
        isempty(left) && return Inf, Inf
        k = argmin([abs(big(f.location) - x) for x in left])
        count(==(left[k]), exact) == f.multiplicity || return Inf, Inf
        x = Float64(abs(big(f.location) - left[k]))
        d, e = max(d, x), max(e, x / f.error)
        filter!(!=(left[k]), left)
    end
    return (any(in(box), left) ? Inf : d), e
end
report(name, found, d, e) = (@printf("%-34s %4d points, multiplicity %s, off by at most %.1e, true/stated %.2f\n", name, length(found),
    join(sort!(unique(f.multiplicity for f in found)), ","), d, e); d < 1e-12 && e <= 1)

# u(z) = ℘(z/p)/p² for the periods 1 and exp(iπ/3), from Arb
function lattice(L)
    p, K = big"2.4375", Nemo.AcbField(256)
    acb(x) = K(BigFloat(real(x)), BigFloat(imag(x)))
    number(x) = complex(BigFloat(Nemo.midpoint(real(x))), BigFloat(Nemo.midpoint(imag(x))))
    τ = cispi(big(1) / 3)
    z₀ = complex(0.75, 0.5)
    u, v = number(Nemo.weierstrass_p(acb(z₀ / p), acb(τ))) / p^2, number(Nemo.weierstrass_p_prime(acb(z₀ / p), acb(τ))) / p^3
    wide(x) = Complex(Twofold(real(x)), Twofold(imag(x)))
    A = Atlas(ODE((z, u, v) -> 6u^2; order=2), Germ(z₀, (wide(u), wide(v))); kernel=PadeKernel(20, 20), tol=1e-12, germ_tol=1e-23)
    box = Box(-L, L, -L, L)
    cover!(A, box)
    points(x) = filter(z -> abs(real(z)) <= L + 1 && abs(imag(z)) <= L + 1, vec([p * (x + a + b * τ) for a in -20:20, b in -20:20]))
    e = number(Nemo.weierstrass_p(K(1) / 2, acb(τ))) / p^2
    ps = points(big(1) / 2)
    zs, hs = zeros(A), zeros(A; value=e)
    return report("℘ = 0", zs, match(zs, [points((1 + τ) / 3); points(2(1 + τ) / 3)], box)...) &
           report("℘ = e, twice at a half-period", hs, match(hs, [ps; ps], box)...)
end

function rational(name, A, s, L)
    box = Box(-L, L, -L, L)
    cover!(A, box)
    ok = true
    for a in (0 // 1, 3 // 2)
        p = numerator(s.value) - Nemo.QQ(a) * denominator(s.value)
        number(x) = complex(BigFloat(Nemo.midpoint(real(x))), BigFloat(Nemo.midpoint(imag(x))))
        exact = [number(x) for (f, m) in Nemo.factor(p) for x in isolate_roots(f) for _ in 1:m]
        found = zeros(A; value=a)
        ok &= report("$name = $a", found, match(found, exact, box)...)
    end
    return ok
end

# u, u′ and J with J′ = -u or -u², to the order n, by the recurrences of P I, u″ = 6u² - z, and P II, u″ = 2u³ + zu + α
function taylor(N, α, z, u, v, n)
    a, s = zeros(Complex{BigFloat}, n + 1), zeros(Complex{BigFloat}, n + 1)
    a[1], a[2] = u, v
    for k in 0:(n - 2)
        s[k + 1] = sum(a[i + 1] * a[k - i + 1] for i in 0:k)
        f = N == 1 ? 6s[k + 1] - (k == 0 ? z : k == 1 ? 1 : 0) :
            2sum(s[i + 1] * a[k - i + 1] for i in 0:k) + z * a[k + 1] + (k == 0 ? α : a[k])
        a[k + 3] = f / ((k + 1) * (k + 2))
    end
    return a, s
end
J(N, α, z, u, v) = N == 1 ? -(v^2 / 2 - 2u^3 + z * u) : v^2 - u^4 - z * u^2 - 2α * u
function around(N, α, germ, box, value; n=36)
    z, (u, v) = big(germ.z), Complex{BigFloat}.(complex.(big.(real.(germ.state)), big.(imag.(germ.state))))
    corners = [complex(box.x1, box.y0), complex(box.x1, box.y1), complex(box.x0, box.y1), complex(box.x0, box.y0)]
    winding = count = zero(z)
    closed = (u, v)
    for (k, target) in enumerate([complex(box.x0, box.y0); corners])
        k == 2 && (closed = (u, v); winding = count = zero(z))
        while abs(big(target) - z) > 1e-30
            a, s = taylor(N, α, z, u, v, n)
            R = minimum(j -> abs(a[j + 1])^(-one(BigFloat) / j), (n - 1, n))
            h = big(target) - z
            abs(h) > R / 8 && (h *= R / 8 / abs(h))
            # J from its first value and the series of its derivative, integrated once more
            f = N == 1 ? -a : -s
            count += h * J(N, α, z, u, v) + sum(j -> f[j + 1] * h^(j + 2) / ((j + 1) * (j + 2)), 0:(n - 2))
            x = evalpoly(h, a)
            winding += log((x - value) / (u - value))
            z, u, v = z + h, x, evalpoly(h, [j * a[j + 1] for j in 1:n])
        end
    end
    turns(x) = (y = x / (2big(π) * im); (round(Int, real(y)), Float64(abs(y - round(real(y))))))
    (p, dp), (w, dw) = turns(count), turns(winding)
    return p, w + (N == 1 ? 2p : p), max(dp, dw, Float64(abs(u - closed[1]) / (1 + abs(u))))
end
function counted(name, N, α, A, L, values)
    box = Box(-L, L, -L, L)
    cover!(A, Box(-L - 0.5, L + 0.5, -L - 0.5, L + 0.5))
    c = first(c for c in A if c.domain isa Disc && center(c) in box)
    germ = germ_at(A.problem, c, center(c))
    ps = count(p -> p.location in box, poles(A))
    tasks = [Threads.@spawn(setprecision(() -> around(N, α, germ, box, big(complex(a))), BigFloat, 128)) for a in values]
    return all(map(values, tasks) do a, t
        p, z, d = fetch(t)
        found = filter(f -> f.location in box, zeros(A; value=a))
        n = sum(f -> f.multiplicity, found)
        @printf("%-34s %4d zeros and %d poles, around the box %d and %d, integers to %.0e; stated errors up to %.1e\n", "$name = $a", n, ps, z, p, d,
            maximum(f -> f.error, found))
        n == z && p == ps && d < 1e-6
    end)
end

function main()
    setprecision(BigFloat, 256) do
        ok = fetch.([Threads.@spawn(f()) for f in (
            () -> lattice(8.0),
            () -> rational("P II, n = 6, u", pii_rational(6), rational_pii(6), 7.0),
            () -> rational("P IV, Okamoto n = 3, u", piv_okamoto(3), rational_piv_okamoto(3), 5.0),
            () -> counted("P I, tritronquée, u", 1, 0, pi_tritronquee(), 7.3, (0.0, 1.0 + 2.0im)),
            () -> counted("P II(1/3), tronquée, u", 2, big(1) / 3, pii_tronquee(big(1) / 3, 7 // 10), 6.1, (0.0, -0.5 + 1.0im)))])
        all(ok) || error("The zeros are not those of the oracle.")
    end
end
abspath(PROGRAM_FILE) == @__FILE__() && main()
