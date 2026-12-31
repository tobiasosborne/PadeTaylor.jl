module TestValidatedTaylor
using PadeTaylor
using Test

contains_(e::Ball, x) = e.lo <= x <= e.hi
contains_(e::ComplexBall, x) = contains_(real(e), real(x)) && contains_(imag(e), imag(x))

@testset "Validated Taylor charts" begin
    eq = ODE((z, u, p) -> -u; order = 2)
    a = validated_taylor(eq, 0, (0, 1); radius = 0.5)
    for z in (big"0.1", complex(big"0.3", big"0.3"), complex(big"0.0", big"-0.45"))
        u, du = enclose_state(a, z)
        @test contains_(u, sin(z)) && contains_(du, cos(z))
        @test contains_(enclosure(a, z), sin(z))
    end
    @test tail_bound(a, 0.2) <= tail_bound(a, 0.4) < 1e-10
    @test_throws DomainError tail_bound(a, 1)
    # A Picard box needs radius × Lipschitz constant below 1.
    @test_throws PadeTaylor.KernelFailure validated_taylor(eq, 0, (0, 1); radius = 1)

    b = validated_taylor(ODE((z, u) -> u; order = 1), 0, (1,); radius = 0.5)
    @test contains_(enclosure(b, big"0.25"), exp(big"0.25"))
    c = validated_taylor(System((z, u) -> (u[2], -u[1]), 2), 0, (0, 1); radius = 0.5)
    @test all(map(contains_, enclose_state(c, big"0.25"), (sin(big"0.25"), cos(big"0.25"))))
end
end
