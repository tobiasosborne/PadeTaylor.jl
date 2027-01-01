using LinearAlgebra: det, I
using SpecialFunctions: airyai, airyaiprime
using Painleve: _states, _wide_place, LawTail, NoTail

# |u - v| against the sum of the stated errors and the rounding of the argument
agrees(u, v, δ; k = 1) = abs(u - v) <= k * (δ + 4eps(abs(Float64(v))))

@testset "A name and a number" begin
    q = hastings_mcleod()
    @test q(0) ≈ 0.3670615515480784 rtol = 1e-15 # Hastings and McLeod 1980; Bornemann 2010
    @test q(20.0) ≈ airyai(20.0) rtol = 1e-13
    @test q(-1e6) ≈ sqrt(5e5) rtol = 1e-15
    @test q(Inf) == 0
    @test q(1) isa Float64 && q(1 + 0im) isa ComplexF64 && abs(q(1) - q(1 + 0im)) < 1e-15
    @test q'(20.0) ≈ airyaiprime(20.0) rtol = 1e-13
    # The boundary value problem on the whole line with 30 digits
    left = PadeTaylor.Asymptotic(Painleve._PII, -im / sqrt(2), 1 // 2; direction = -1, amplitude = 1 / 2, digits = 60)
    line = setprecision(() -> Painleve._hastings_mcleod_line(left, 30), BigFloat, 264)
    for x in (-15.3, -7.0, -2.5, 0.1, 3.3)
        v, δ = value_and_error(q, x)
        w, e = Float64.(derivatives(line, big(x), Val(2))[1:2])
        @test agrees(v, w, δ) && δ < 1e-14 * max(abs(v), 1e-20)
        d = q'(x)
        @test abs(d - e) < 2e-14 * (1 + abs(e))
    end
    xs = collect(-9:0.37:9)
    @test read(q, xs) == q.(xs)
    @test Painleve.residual !== nothing && isnan(q(NaN))
    u = pi_tritronquee()
    @test abs(u(1e8) + sqrt(1e8 / 6)) < 1e-11 || abs(u(1e8) - sqrt(1e8 / 6)) < 1e-11
    # Real poles lie in the table.
    r = pii_rational(3)
    x = 2.3
    @test r(x) ≈ real(Painleve.atlas(r)(complex(x))) rtol = 1e-13
    for p in poles(r)
        abs(imag(p.location)) < 1e-12 || continue
        y = real(p.location) + 1e-6
        @test abs(r(y)) > 1e5
    end
end

@testset "Initial data, and out to infinity" begin
    data = ((PI(), 0, (0.1, 0.2), -1), (PII(1 // 7), 0, (0.1, 0.2), -1), (PIV(0.3, -0.5), 0, (0.4, 0.2), 1),
            (PIII(0.1, 0.2, -1.0, 1.0), 1, (0.7, 0.2), 1), (PV(-0.1, 0.2, 0.3, -0.5), 1, (-0.4, 0.2), 1))
    for (e, z, s, side) in data
        u = painleve(e, z, s)
        @test u(z) ≈ s[1] rtol = 1e-15
        @test u'(z) ≈ s[2] rtol = 1e-13
        v = u(1e5side)
        @test isfinite(v) && u(1e5side) == v
        # The law at infinity against the charts, which know nothing of it
        t = side > 0 ? u.line.right : u.line.left
        @test t isa LawTail
        y = 1.3Painleve._inner(t, side)
        cover!(u, Point(complex(Float64(_wide_place(u.coordinate, y)))))
        w = _states(atlas(u), u.coordinate)(y)
        l = t.states(y)
        @test abs(l[1] - w[1]) < 1e-11 * (1 + abs(l[1])) && abs(l[1] - w[1]) <= l[3] + w[3] + 1e-16
        @test abs(l[2] - w[2]) < 1e-11 * (1 + abs(l[2]))
    end
    # P VI on each of the three intervals of the line, against a rational solution
    R = pvi_rational(3, 1 // 3, 1 // 5)
    e = equation(R)
    for x in (0.4, 3.0, -2.0)
        u = painleve(Equation{6}(parameters(e)), x, (R(x), R'(x)))
        for y in (x > 1 ? (1.1, 5.0, 10.0) : x < 0 ? (-10.0, -5.0, -0.2) : (0.05, 0.7, 0.95))
            @test u(y) ≈ R(y) rtol = 1e-9
        end
    end
    a = painleve(PVI(1.1, 0.2, 0.3, -1), 0.5, (0.4, 0.2))
    for (x, y) in ((1e-3, 1e-10), (1 - 1e-3, 1 - 1e-10))
        b = painleve(PVI(1.1, 0.2, 0.3, -1), x, (a(x), a'(x)))
        @test b(y) ≈ a(y) rtol = 1e-7
    end
    # Where no law is known the answer is an error that says so.
    @test_throws Painleve.OutOfReach painleve(PI(), 0, (0.1, 0.2))(1e5)
    @test_throws DomainError painleve(PIII(0.1, 0.2, -1.0, 1.0), 1, (0.7, 0.2))(-1.0)
end

@testset "States far out are wide" begin
    u = hastings_mcleod()
    for x in (-20.0, -50.0, -300.0, -1e4, -1e8)
        v, w, δv, δw = _states(atlas(u), Direct())(x)
        y = big(x)
        s = sqrt(-y / 2) * (1 + 1 / (8y^3) - 73 / (128y^6) + big(10657) / (1024y^9))
        @test abs(big(v) - s) < 1e5 * sqrt(-y) / abs(y)^12 + 1e-28 * abs(s) && δv < 1e-25 * abs(s) || x == -20.0
    end
end

@testset "Images under Bäcklund transformations" begin
    s0 = Backlund(PII(0), :s0)
    for u in (hastings_mcleod(), ablowitz_segur(0.5), pii_tronquee(0, 0.3))
        v = map(s0, u)
        for x in (-1e6, -300.0, -4.0, 1.5, 8.0, 12.0, 30.0, 1e6)
            a, b = derivatives(u, x, Val(2))
            w, δ = value_and_error(v, x)
            δa, δb = Painleve._with_line(t -> Painleve._errors(t, x), (l, i) -> Painleve._errors(l.pieces[i], x), u, x)
            p = 2big(a)^2 - 2big(b) + x # with the digits that are lost where p is small
            @test abs(w - (a - 1 / p)) <= δ + δa + (4abs(a) * δa + 2δb) / abs2(p) + 4eps(w)
            @test δ < 1e-12 * max(abs(w), 1e-3)
        end
    end
end

@testset "Between the nodes of the table and next to its poles" begin
    for (u, s, lo, hi) in ((pii_rational(1), Painleve.rational_pii(1), -9.0, 9.0), (pii_rational(3), Painleve.rational_pii(3), -9.0, 9.0), (piv_hermite(2, 3), Painleve.rational_piv_hermite(2, 3), -8.0, 8.0),
            (piii_rational(3, 3 // 7), Painleve.rational_piii(3, 3 // 7), 0.02, 20.0), (pvi_rational(3, 1 // 3, 1 // 5), Painleve.rational_pvi(3, 1 // 3, 1 // 5), 0.02, 0.98))
        u(lo), u(hi)
        l, c = u.line, Painleve.coordinate(Painleve.equation(s))
        near = unique(p.pole for p in l.pieces if p.near >= 0 && lo < p.pole < hi)
        xs = [range(lo, hi; length = 1501); l.edges; prevfloat.(l.edges); near; [p + d * 10.0^-k for p in near for k in 1:20 for d in (-1, 1)]]
        bad = filter(filter(x -> lo <= x < hi && Painleve._piece(l, x) > 0, xs)) do x
            a, b = setprecision(() -> real.(Painleve._physical_state(s, c, complex(big(x)), 0)), BigFloat, 300)
            p = l.pieces[Painleve._piece(l, x)]
            (v, w), (δv, δw) = Painleve._state(p, x), Painleve._errors(p, x)
            isinf(v) ? !(isinf(δv) && isinf(δw) && minimum(p -> abs(x - p), near) < 1e-15) : !(abs(v - a) <= δv && abs(w - b) <= δw && δv < 1e-11 * (1 + abs2(a)))
        end
        @test isempty(bad)
    end
    u = pii_rational(1) # -1/x
    for x in (0.0, 1e-50, 0.0im)
        v, δ = value_and_error(u, x)
        @test isinf(v) && δ == Inf && isinf(u'(x))
    end
    @test u(1e-12) ≈ -1e12 rtol = 1e-14
end

@testset "No digits left" begin
    q = hastings_mcleod()
    for x in (105.0, 200.0, 1e300, Inf, 1e300 + 1e299im)
        v, δ = value_and_error(q, x)
        @test abs(v) < 1e-300 && 0 < δ < 1e-300
    end
    # 0.1f0 prints as 0.1 and is another number.
    @test painleve(PII(0.1f0), 0, (0.2, 0.3)).key != painleve(PII(0.1), 0, (0.2, 0.3)).key
    @test pi_tronquee(0.5im).key != pi_tronquee(0.5f0im).key && pii_tronquee(0, 0.1).key != pii_tronquee(0, 0.1f0).key
end

@testset "Kept between sessions" begin
    mktempdir() do dir
        withenv("PAINLEVE_STORE" => dir) do
            a = ablowitz_segur(0.37)
            v, c = a(-4.2), a(-1 + 2im)
            @test !isempty(readdir(Painleve.store()))
            b = ablowitz_segur(0.37)
            @test @elapsed(b(-4.2)) < 1 && b(-4.2) === v && b(-1 + 2im) === c && b(-50.0) === a(-50.0)
            @test ablowitz_segur(0.38)(-4.2) != v
            # What holds pointers of Nemo is not kept, and made again.
            r, x = pii_rational(3), 0.4 + 0.3im
            w = r(x)
            @test isempty(Painleve._written(atlas(r))) && pii_rational(3)(x) === w
            # A damaged file is made again.
            for f in readdir(Painleve.store(); join = true)
                write(f, read(f)[1:(end - 9)])
            end
            @test ablowitz_segur(0.37)(-4.2) === v
        end
    end
end

# F₂ = det(1 - K) and F₁ = det(1 - V), F₄ = (det(1 - V) + det(1 + V))/2 with V(x, y) = Ai((x + y)/2 + s)/2 on (0, ∞): Bornemann, Math. Comp. 79 (2010), 871
function fredholm(s; n = 90, far = 2 * (13 - s))
    xs, ws = Painleve._gauss(n, Float64)
    x, w = far .* (1 .+ xs) ./ 2, far .* ws ./ 2
    V = [sqrt(a * b) * airyai((y + z) / 2 + s) / 2 for (a, y) in zip(w, x), (b, z) in zip(w, x)]
    F₁, F₋ = det(I - V), det(I + V)
    return F₁, F₁ * F₋, (F₁ + F₋) / 2
end
@testset "Tracy and Widom" begin
    for s in (-5.0, -3.0, -1.3, 0.0, 1.7, 3.0)
        for (β, v) in zip((1, 2, 4), fredholm(s))
            F = tracy_widom(β)
            @test abs(F(s) - v) < 1e-14
            @test abs(F(s) + ccdf(F, s) - 1) < 1e-15 && abs(exp(logcdf(F, s)) - F(s)) < 1e-15
            h = 1e-3
            @test abs(F'(s) - (8(F(s + h) - F(s - h)) - F(s + 2h) + F(s - 2h)) / 12h) < 1e-11
            @test (s < 0 ? quantile(F, F(s)) : quantile(F; upper = ccdf(F, s))) ≈ s rtol = 1e-13 atol = 1e-13
        end
    end
    # Bornemann, Markov Process. Relat. Fields 16 (2010), Table 10. His F₄(x) is F₄(√2 x) here.
    for (β, want) in ((1, (-1.2065335745, 1.6077810345, 0.2934645240, 0.1652429384)), (2, (-1.7710868074, 0.8131947928, 0.2240842036, 0.0934480876)),
                      (4, (-2.3068848932, 0.5177237207, 0.1655094943, 0.0491951565)))
        F, k = tracy_widom(β), β == 4 ? sqrt(2) : 1.0
        @test maximum(abs, (mean(F) / k, var(F) / k^2, skewness(F), kurtosis(F)) .- want) < 1.1e-10
    end
    F = tracy_widom(2)
    @test ccdf(F, quantile(F; upper = 1e-25)) ≈ 1e-25 rtol = 1e-12
    for β in (1, 2, 4), x in (-16.0, 18.0) # from the table to the laws
        G = tracy_widom(β)
        @test logcdf(G, prevfloat(x)) ≈ logcdf(G, nextfloat(x)) rtol = 1e-13
    end
    @test F(Inf) == 1 && F(-Inf) == 0 && F(-60.0) == 0 && isfinite(logcdf(F, -60.0))
    @test abs(F(-2.0 + 0im) - F(-2.0)) < 1e-14
end
