@testset "Airy crossings by quadrature" begin
    # Polynomial exactness on [0,1] and both sides of the degree cutoff.
    r = AiryRule(12)
    for k in 0:23
        @test Arblib.contains_zero(sum(r.nodes.^k .* r.weights.^2) - inv(Arb(k+1)))
    end
    @test !Arblib.contains_zero(sum(r.nodes.^24 .* r.weights.^2) - inv(Arb(25)))
    @test_throws ArgumentError AiryRule(0)
    @test_throws ArgumentError airy_count(0,-2; endpoint=0)
    @test_throws ErrorException airy_count(0,-2; n=10)
    @test airy_count(0,-5.8) == 3
    @test airy_count(-2,-7) == 3
    @test airy_count(2,-7) == 5
    @test count(>(0.5), airy_occupations(-5.8)) == 3
    z = airy_crossing(0, -1.82; steps=6)
    c = enclose_crossing(0, z)
    @test c.level == c.left == 1
    @test c.right == 0
    @test BigFloat(airy_crossing(0, -1.8; rule=AiryRule(80), span=19, steps=6)) in c.interval
    @test ballradius(c.interval) < big"1.01e-32"
    @test airy_determinant(0, c.interval.lo) < 0
    @test airy_determinant(0, c.interval.hi) > 0
    @test_throws ErrorException enclose_crossing(0,-2)
    @test_throws ArgumentError enclose_crossing(0,-2; radius=0)
end

@testset "Far down and off the real axis" begin
    setprecision(Arb, 160) do
        # A long interval: the error bound of the quadrature has to adapt its contour
        z = airy_crossing(1, -26.56166; rule=AiryRule(210), steps=4)
        @test enclose_crossing(1, z; radius=1//big(10)^30, n=190, endpoint=20).level == 30
        # Analytic in E: real on the real axis, and Cauchy's mean value
        w = [airy_crossing(1 + 0.5cispi(k / 8), -1.2458; steps=6) for k in 0:15]
        m = sum(w) / 16
        @test abs(ComplexF64(m) - Float64(airy_crossing(1, -1.2458; steps=6))) < 1e-12
    end
end
