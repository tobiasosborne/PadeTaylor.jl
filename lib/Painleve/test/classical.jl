# Tests of src/classical.jl.
using PadeTaylor: derivatives, Box
using SpecialFunctions
using Painleve: rgamma, pfq, special, Direct, Exponential, Logistic

@testset "the hypergeometric series and Γ" begin
    setprecision(BigFloat, 256) do
        for z in (0.3 + 0.2im, -3.7 + 1.1im, 12.5 - 7.0im, -0.5 + 0im, 5 + 0im)
            @test ComplexF64(rgamma(z)) ≈ 1 / gamma(z) rtol = 1e-13
        end
        z = big"0.31" + big"1.7" * im
        @test abs(rgamma(z + 1) * z / rgamma(z) - 1) < 1e-74
        @test abs(rgamma(big"0.5" + 0im)^2 * big(π) - 1) < 1e-74
        x = big"1.3" - big"0.4" * im
        @test abs(pfq((), (), x) / exp(x) - 1) < 1e-75
        @test abs(pfq((1,), (2,), x) * x - expm1(x)) < 1e-74
        t = big"0.4" + big"0.5" * im
        @test abs(pfq((1, 1), (2,), t) * t + log(1 - t)) < 1e-74
    end
end

box = [complex(x, y) for x in (-2.3, 0.4, 1.7) for y in (-1.9, 0.6, 2.2)]
@testset "the special functions" begin
    k = -cbrt(1 / 2)
    for z in box
        s = airy_solution(1; combination = (0.7, 0.2im))
        φ = ComplexF64.(special(s, z))
        @test φ[1] ≈ 0.7airyai(k * z) + 0.2im * airybi(k * z) rtol = 1e-12
        @test φ[2] ≈ k * (0.7airyaiprime(k * z) + 0.2im * airybiprime(k * z)) rtol = 1e-12
        for ν in (0.3, 2.0, 0.0, -1.6)
            s = bessel_solution(0, ν; combination = (0.7, 0.2im), coordinate = Direct())
            C(ν) = 0.7besselj(ν, z) + 0.2im * bessely(ν, z)
            φ = setprecision(() -> ComplexF64.(special(s, z)), BigFloat, 700)
            @test φ[1] ≈ C(ν) rtol = 1e-11
            @test φ[2] ≈ (C(ν - 1) - C(ν + 1)) / 2 rtol = 1e-11
        end
        # M(1/2, 3/2, -z²) is an error function, and D_{-1} too.
        s = paraboliccylinder_solution(0, 0; ε = -1)
        @test ComplexF64(special(s, z)[1]) ≈ sqrt(π / 2) * erfc(z) rtol = 1e-11
        # M(ν+1/2, 2ν+1, 2iz) and U are Bessel functions.
        ν = 0.3
        s = kummer_solution(0, -ν - 0.5, 0.5 - ν; coordinate = Direct())
        w = 2im * z
        @test ComplexF64(special(s, w)[1]) ≈ gamma(1 + ν) * exp(im * z) * (z / 2)^(-ν) * besselj(ν, z) rtol = 1e-11
        s = kummer_solution(0, -ν - 0.5, 0.5 - ν; coordinate = Direct(), combination = (0, 1))
        real(z) > 0 && @test ComplexF64(special(s, 2z)[1]) ≈ exp(z) * besselk(ν, z) / sqrt(π) * (2z)^(-ν) rtol = 1e-11
    end
    # F(1/2, 1/2; 1; m) is the elliptic integral 2K(m)/π, and the derivative E enters its slope.
    s = gauss_solution(0, 0.5, 0.5, 0.5; coordinate = Direct())
    for m in (0.2, 0.7, 0.95, -4.0)
        f, g = Float64.(real.(special(s, m)))
        @test f ≈ 2ellipk(m) / π rtol = 1e-13
        @test g ≈ (ellipe(m) - (1 - m) * ellipk(m)) / (m * (1 - m)) / π rtol = 1e-12
    end
end

const A, B, N3 = 0.37 + 0.21im, 0.52 - 0.33im, 0.44 - 0.27im
mixed = (1, 0.6 + 0.8im)
samples(n) = [
    [airy_solution(n + 1; combination = c, ε) for c in ((1, 0), mixed) for ε in (1, -1)];
    [bessel_solution(n, ν; combination = c, coordinate) for (ν, c, coordinate) in ((A, mixed, Exponential()), (0, (1, 0), Direct()), (1, (0, 1), Direct()))];
    [paraboliccylinder_solution(n, A; combination = mixed, ε, family) for ε in (1, -1) for family in 1:3 if family < 3 || n > 0];
    [kummer_solution(n, A, B; combination = c, coordinate) for (c, coordinate) in (((1, 0), Direct()), (mixed, Exponential()))];
    [gauss_solution(n, A, N3, B; combination = c, coordinate) for (c, coordinate) in (((1, 0), Direct()), (mixed, Exponential()), (mixed, Logistic()))]
]
@testset "the closed forms solve their equations, size $n" for n in (0, 1, 2, 5, 10)
    worst = maximum(samples(n)) do s
        r = maximum(ζ -> Float64(residual(s, ζ)), (0.71 + 0.43im, -0.52 + 1.37im, 1.13 - 0.86im))
        r < 1e-72 || println(s, " ", r)
        r
    end
    @test worst < 1e-72
end

@testset "the poles" begin
    for (s, b) in ((airy_solution(3; combination = mixed), Box(-4.0, 4.0, -4.0, 4.0)), (bessel_solution(2, A; combination = mixed), Box(-1.0, 1.7, -2.0, 2.0)),
            (paraboliccylinder_solution(3, A; combination = mixed), Box(-2.0, 2.0, -2.0, 2.0)), (kummer_solution(2, A, B; combination = mixed), Box(0.0, 2.0, -2.0, 2.0)),
            (gauss_solution(2, A + im, N3, B; combination = mixed, coordinate = Logistic()), Box(-3.0, 3.0, -2.0, 2.0)))
        ps = taupoles(s, b)
        @test !isempty(ps)
        for p in ps
            h = big"1e-25" * im
            @test abs(s(p.location + h) * h / p.residue - 1) < 1e-20
        end
    end
end
