# The arithmetic under the predicates: error bounds that hold, signs that are exact.

module NumberTests

using PadeTaylor, Random, Test
using PadeTaylor: Root, Filtered, Exact, frame, circleframe, place, square_in, toapprox, Span, mid, width, Approx, Surd, exact, sgn
using PadeTaylor: tofloat, twice, square, UNKNOWN, boundarycurve, circlequartic, realroots, curvepoint, enclose
using ..Families: Q

"A random expression, evaluated in `Approx` and exactly at once."
function expression(rng, level)
    if level == 0
        x = ldexp(randn(rng), rand(rng, -30:30))
        return Approx(x), Q(x)
    end
    (a, A), (b, B) = expression(rng, level - 1), expression(rng, level - 1)
    k = rand(rng, 1:5)
    k == 1 && return a + b, A + B
    k == 2 && return a - b, A - B
    k == 3 && return a * b, A * B
    k == 4 && return twice(a) - a * b, 2A - A * B
    # A cancellation that leaves only rounding.
    return (a + b) - a, B
end

function broken(rng, n)
    return count(1:n) do _
        a, A = expression(rng, 5)
        isfinite(a.v) || return false
        s = sgn(a)
        abs(Q(a.v) - A) > Q(a.e) || (s != UNKNOWN && s != sign(A))
    end
end

# oracle: exact
@testset "Error bounds enclose the exact value" begin
    @test broken(Xoshiro(1), 3000) == 0
    # The bound is of the size of the rounding, so that signs are usually known.
    a = (Approx(0.1) + Approx(0.2)) * Approx(0.3)
    @test 0 < a.e < 1.0e-16
    # √ of an exact value and of one with error.
    for (v, e) in ((2.0, 0.0), (1.0e-300, 0.0), (3.0, 0.25), (0.01, 0.01), (0.0, 1.0e-20), (1.0e300, 1.0e280))
        r = sqrt(Approx(v, e))
        for x in (max(Q(v) - Q(e), 0), Q(v), Q(v) + Q(e))
            low, high = Q(r.v) - Q(r.e), Q(r.v) + Q(r.e)
            @test (low <= 0 || low^2 <= x) && x <= high^2
        end
    end
    # Overflow and underflow leave the sign open instead of guessing it.
    @test sgn(Approx(1.0e300) * Approx(1.0e300) - Approx(1.0e300) * Approx(1.0e300)) == UNKNOWN
    @test sgn(Approx(1.0e-300) * Approx(1.0e-300)) == UNKNOWN
end

# oracle: independent the exact point is enclosed at 200 bits
@testset "Crossings with an ellipse enter the filter with their rounding" begin
    rng = Xoshiro(8)
    checked = 0
    for _ in 1:60
        a, b, c = complex(randn(rng), randn(rng)), complex(randn(rng), randn(rng)), complex(randn(rng), randn(rng))
        e, d = BernsteinEllipse(a, b, 1.1 + rand(rng)), Disc(c, 0.5 + 2rand(rng))
        fe, ρe = circleframe(Exact(), d)
        f, ρ = circleframe(Filtered(), d)
        x, y, w = boundarycurve(fe, e)
        for r in realroots(circlequartic(x, y, w, ρe))
            rounded = curvepoint(Filtered(), x, y, w, ρ, r, exact(f.scale))
            point = curvepoint(x, y, w, ρe, r)
            for (v, u, s) in ((rounded.x, point.x, exact(f.scale)), (rounded.y, point.y, exact(f.scale)), (rounded.w, point.w, Q(1)))
                span = enclose(u, 200)
                @test Q(v.v) - Q(v.e) <= span.lo * s && span.hi * s <= Q(v.v) + Q(v.e)
                checked += 1
            end
        end
    end
    @test checked > 150
end

# After an overflow only the sign is claimed, and any operation on it has an infinite bound.
holds(a::Approx, x) = a.e == Inf || (isinf(a.v) ? sign(a.v) == sign(x) && (a + a).e == Inf : abs(Q(a.v) - x) <= Q(a.e))

# oracle: exact
@testset "Data enter the filter with their rounding" begin
    # Every number a predicate starts from: differences of coordinates, squares of lengths, constants.
    rng = Xoshiro(6)
    number() = ldexp(randn(rng), rand(rng, (-1060, -300, -60, 0, 0, 0, 60, 300)))
    near(x) = x * (1 + rand(rng, -9:9) * 2.0^-rand(rng, (10, 30, 52)))
    @test all(1:4000) do _
        r = abs(number()) + 5.0e-324
        o = complex(number(), number())
        z = rand(rng, Bool) ? complex(near(real(o)), near(imag(o))) : complex(number(), number())
        f, g = frame(Filtered(), o, r), frame(Filtered(), exact(o), r)
        s, t = Q(f.scale), g.scale
        w = exact(z) - exact(o)
        all(k -> holds(place(f, z)[k], s * (k == 1 ? real(w) : imag(w))) && holds(place(g, z)[k], t * (k == 1 ? real(w) : imag(w))), 1:2) &&
            holds(square_in(f, r), (Q(r) * s)^2) && holds(square_in(g, r), (Q(r) * t)^2) &&
            holds(square_in(f, Root(r)), Q(r) * s^2) && holds(toapprox(Q(r) / 3), Q(r) / 3)
    end
end

# oracle: exact
@testset "Rounding a rational to Float64" begin
    rng = Xoshiro(4)
    some() = big(rand(rng, Int128)) // (big(rand(rng, UInt128)) + 1) * Q(2)^rand(rng, -900:900)
    for x in [some() for _ in 1:200], bits in (8, 256)
        v = setprecision(() -> tofloat(x), BigFloat, bits) # at any precision
        # The nearest: not farther than either neighbour.
        @test abs(Q(v) - x) <= min(abs(Q(prevfloat(v)) - x), abs(Q(nextfloat(v)) - x))
    end
    @test tofloat(Q(0.1)) == 0.1 && tofloat(Q(-5.0e-324)) == -5.0e-324 && tofloat(Q(2)^1100) == Inf && tofloat(Q(0)) === 0.0
    @test tofloat(1 + 1 // big(2)^53) == 1 && tofloat(1 + 1 // big(2)^53 + 1 // big(2)^300) == nextfloat(1.0)
end

# oracle: exact
@testset "A BigFloat is read exactly at any precision" begin
    for x in (1 // big(3), -big(7)^500 // 3, 5 // big(3)^400), bits in (100, 1000)
        y = setprecision(() -> BigFloat(x), BigFloat, bits)
        value = setprecision(() -> Q(y), BigFloat, bits)
        @test abs(value - x) <= 4 * abs(x) / big(2)^bits && exact(y) == value == setprecision(() -> exact(y), BigFloat, 20)
    end
    @test exact(big"0.0") == 0 && exact(big"-3.0") == -3 && exact(big(2.0)^70) == Q(2)^70
end

# oracle: independent
@testset "Signs of a + b√d, nested twice" begin
    rng = Xoshiro(2)
    small() = Q(rand(rng, -3:3) // rand(rng, 1:2))
    value(x::Q) = BigFloat(x)
    value(p::Surd) = value(p.a) + value(p.b) * sqrt(value(p.d))
    wrong = setprecision(BigFloat, 400) do
        count(1:4000) do _
            e = Q(rand(rng, 0:5))
            in1(a, b) = Surd{Q}(a, b, e)
            x = in1(small(), small())
            d = in1(small(), small())
            s = value(x)
            sgn(x) == (abs(s) < 1.0e-60 ? 0 : sign(s)) || return true
            sgn(d) >= 0 || return false
            y = Surd{Surd{Q}}(x, in1(small(), small()), d)
            t = value(y.a) + value(y.b) * sqrt(max(value(y.d), 0))
            return sgn(y) != (abs(t) < 1.0e-60 ? 0 : sign(t))
        end
    end
    @test wrong == 0
    @test sgn(Surd{Q}(Q(-7), Q(5), Q(2))) == 1       # 5√2 > 7, by one part in 100
    @test sgn(Surd{Q}(Q(2), Q(-1), Q(4))) == 0       # a square root that is rational
end

# oracle: exact squares of rationals bound a root
@testset "Enclosures contain the number and are narrow" begin
    rng = Xoshiro(5)
    some() = Q(rand(rng, -999:999) // rand(rng, 1:999)) * Q(2)^rand(rng, -300:300)
    bad = count(1:300) do _
        bits = rand(rng, 20:200)
        a, b = some(), some()
        A, B = Span(a, bits), Span(b, bits)
        r = sqrt(Span(abs(a), bits))
        narrow(s) = width(s) <= abs(mid(s)) * Q(2)^(6 - bits)
        !(a in A && a + b in A + B && a * b in A * B && r.lo^2 <= abs(a) <= r.hi^2 && narrow(A) && narrow(A * B) && narrow(r)) ||
            !iszero(b) && !(a / b in A / B)
    end
    @test bad == 0
    @test width(sqrt(Span(Q(9 // 4), 20))) == 0      # a root that is rational is exact
end

# oracle: exact the roots are chosen first
@testset "Roots of polynomials are isolated and refined" begin
    rng = Xoshiro(9)
    bad = count(1:60) do i
        # (x - a)(x - b)(x² - c) with rational a, b and c > 0; c is a square now and then.
        a, b, c = Q(rand(rng, -9:9) // 7), Q(rand(rng, -9:9) // 5), Q(rand(rng, 1:9) // rand(rng, 1:4)) * Q(10)^rand(rng, (-20, 0, 20))
        p = reduce(PadeTaylor.polymul, (Q[-a, 1], Q[-b, 1], Q[-c, 0, 1]))
        roots = [PadeTaylor.refine(r, 200) for r in PadeTaylor.realroots(p)]
        near(r) = r.lo <= a <= r.hi || r.lo <= b <= r.hi || (r.lo * r.hi >= 0 && min(r.lo^2, r.hi^2) <= c <= max(r.lo^2, r.hi^2))
        distinct = length(unique([a, b])) + 2 - count(z -> z^2 == c, unique([a, b]))
        !(length(roots) == distinct && all(near, roots) && all(r -> r.hi - r.lo <= max(abs(r.lo), abs(r.hi)) * Q(2)^-200, roots))
    end
    @test bad == 0
end

end # module
