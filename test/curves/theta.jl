@testset "Riemann theta" begin
    # A rectangular sum in the original coordinates and characteristic.
    τ = ComplexF64[0.29+0.33im 0.30+0.2im; 0.30+0.2im -0.6+0.84im]
    z = [1.25 - 0.41im, -0.68 + 0.23im]
    a, b = [0.25, -0.5], [2 / 3, 0.125]
    ref = sum(-16:16) do j
        sum(-16:16) do k
            u = [j, k] + a
            exp(π * im * sum(u .* (τ * u + 2(z + b))))
        end
    end
    @test riemann_theta(z, τ; characteristic = (a, b)) ≈ ref rtol = 5e-14

    # Periods, quasi-periods and parity.
    θ = riemann_theta(z, τ)
    p, q = [2, -1], [1, -1]
    factor = exp(-π * im * sum(q .* (τ * q + 2z)))
    @test riemann_theta(z + p + τ * q, τ) ≈ factor * θ rtol = 1e-13
    @test riemann_theta(-z, τ) ≈ θ rtol = 1e-13
    @test abs(riemann_theta(0.0, 1im; characteristic = (1 / 2, 1 / 2))) < 1e-14

    # The imaginary transformation collapses a wide Gaussian to one term.
    thin = riemann_theta(0.0, 1e-12im; report = true)
    @test thin.terms == 1
    @test thin.value ≈ 1e6
    @test riemann_theta(100im, 1im; scaled = true) ≈ riemann_theta(0, 1im)
    @test riemann_theta(500im, 1000im) == 2
    @test riemann_theta(1000im, fill(2000im, 1, 1)) == 2
    @test riemann_theta(Any[0, 500im], [im 0; 0 1000im]) ≈ 2riemann_theta(0, 1im)
    @test riemann_theta([0.0], 1im; characteristic = ([0.5], [0.0])) ≈
        riemann_theta(0.5im, 1im) * exp(-π / 4)
    @test_throws OverflowError riemann_theta(100im, 1im)
    @test_throws ArgumentError riemann_theta(0, 1im; maxterms = 1)
    @test_throws ArgumentError riemann_theta(0, 0.5)
    @test_throws ArgumentError riemann_theta(z, [im 0; 1 im])
    @test_throws ArgumentError riemann_theta(z, [im 2im; 2im im])
    @test_throws DimensionMismatch riemann_theta([0], τ)
    @test_throws DimensionMismatch riemann_theta(z, τ; characteristic = ([0], b))
    @test riemann_theta(Float64[], zeros(ComplexF64, 0, 0)) == 1

    setprecision(BigFloat, 256) do
        # Jacobi's triple product, independently of any lattice enumeration.
        function product3(x, period)
            q, w = exp(big(π) * im * period), exp(2big(π) * im * x)
            return prod((1 - q^(2k)) * (1 + w * q^(2k - 1)) * (1 + q^(2k - 1) / w) for k in 1:56)
        end
        t = (1 + 4im) / big(5)
        v = Complex{BigFloat}[(j + im) / big(17) for j in 1:3]
        small = riemann_theta(v[1], t; tol = big"1e-15", report = true)
        @test abs(small.value - product3(v[1], t)) <= small.tail
        @test small.tail <= big"1e-15" * exp(big(π) * imag(v[1])^2 / imag(t))

        # Qℤ³ consists precisely of triples with even sum. The two products
        # select that parity by averaging the constant and the sign characters.
        Q = [1 0 0; -1 1 1; 0 -1 1]
        oracle = (prod(x -> product3(x, t), v) + prod(x -> product3(x + 1 // 2, t), v)) / 2
        value = riemann_theta(transpose(Q) * v, t * (transpose(Q) * Q))
        @test value isa Complex{BigFloat}
        @test abs(value - oracle) < big"1e-70"

        # Independent blocks do not require a Cartesian product of truncations.
        D = [i == j ? t : zero(t) for i in 1:10, j in 1:10]
        d = riemann_theta(fill(v[1], 10), D; maxterms = 200, report = true)
        @test abs(d.value - product3(v[1], t)^10) < big"1e-70"
        @test d.terms <= 200
    end
end
