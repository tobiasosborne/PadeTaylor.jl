using Test, Random

@testset "Outward arithmetic" begin
    rng = Xoshiro(0x190050)
    Q = Rational{BigInt}
    for T in (Float64, BigFloat)
        R, C = Ball{T}, ComplexBall{T}
        @test iszero(R(0))
        @test isone(R(1))
        @test iszero(C(1, 2) - C(1, 2))
        @test R(1//3) in R(0, 1)
        @test C(1//3, 0) in ball(complex(T(1), T(0)), 1)
        @test !(0 in R(1, 2))
        @test_throws DomainError inv(R(-1, 1))
        @test_throws DomainError inv(C(R(-1, 1), R(-1, 1)))
        @test_throws DomainError log(C(-1, 0))
        @test_throws DomainError R(-1, 1) < R(0)
        @test_throws DomainError R(Inf)
        @test 0 in abs2(R(-1, 2))
        @test 4 in abs2(R(-1, 2))
        @test 2 in abs(C(0, R(-2, 1)))
        for _ in 1:60
            a,b,c,d = [Q(rand(rng, Int)) / (big(2)^70 + rand(rng, UInt)) for _ in 1:4]
            for (A, x, y) in ((R, a, b), (C, complex(a, b), complex(c, d)))
                @test x in A(x)
                for f in (+, -, *, /)
                    @test f(x, y) in f(A(x), A(y))
                end
                for n in (-4, -1, 0, 1, 2, 5)
                    @test x^n in A(x)^n
                end
            end
        end
        for x in (big(2)^120 + 1, -(big(2)^423 - 1) // (big(2)^430 - 99))
            y = R(x)
            @test Q(y.lo) <= x <= Q(y.hi)
        end
    end
    for x in (nextfloat(0.0), floatmin(), 0x1p-969, prevfloat(0x1p-969), nextfloat(0x1p-969)),
        y in (0.25, -0.75, nextfloat(1.0), -2.0)
        p = Ball(x) * Ball(y)
        @test Q(p.lo) <= Q(x) * Q(y) <= Q(p.hi)
    end
    # In particular the active precision cannot truncate an input on negation.
    a = setprecision(400) do
        Ball(nextfloat(BigFloat(1)))
    end
    @test setprecision(40) do
        Q((-a).lo) == -Q(a.hi) && Q((-a).hi) == -Q(a.lo)
    end
end

@testset "Ball series and workspace jets" begin
    for T in (Float64, BigFloat), B in (Ball{T}, ComplexBall{T})
        x = B <: Real ? B(1//4) : B(1//4, 1//8)
        a = Series([x, one(x), zero(x), 3x, x / 2, x^2])
        for f in (exp, log, sin, cos, tan, sinh, cosh, tanh, asin, atan, sqrt, a -> a^(1//3))
            b = f(a)
            ref = setprecision(512) do
                f(map(y -> big(midpoint(y)), a))
            end
            @test all(k -> ref[k] in b[k], eachindex(b))
        end
        eq = ODE((z, u, v) -> 6u^2 + z; order=2)
        ws = JetWorkspace(eq, B, 16)
        for z in (x, -x, zero(x))
            u = jet!(ws, z, (x, 1), 1//3)
            Q = B <: Real ? Rational{BigInt} : Complex{Rational{BigInt}}
            ref = jet(eq, Q(midpoint(z)), (Q(midpoint(x)), 1), big(1)//3, 16)
            @test all(k -> ref[k] in u[k], eachindex(u))
        end
        rot = System((z, u) -> (u[2], -u[1]), 2)
        s, c = jet(rot, zero(B), (zero(B), one(B)), 1, 12)
        @test all(k -> (-1)^(k ÷ 2)//factorial(k) in (isodd(k) ? s : c)[k], 0:12)
    end
end
