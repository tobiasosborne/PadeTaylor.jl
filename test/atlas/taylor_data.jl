@testset "Finite Taylor data" begin
    v = [1.0, 0.5, 0.125, 1/48, 1/384, 1/3840, 1/46080]
    d = TaylorData(v, 3.0, 0.5)
    v[1] = 0
    @test jet(d)[0] == 1
    @test order(d) == 6
    @test occursin("degree 6", sprint(show, d))
    @test_throws ArgumentError JetWorkspace(d, Float64, 9)
    @test_throws ArgumentError TaylorData(Float64[])
    @test_throws ArgumentError TaylorData([1., Inf])
    @test_throws ArgumentError build(PadeKernel(4, 3), d)
    c = makechart(FromTaylor(TaylorKernel()), d; tol=1e-8, sheet=:data)
    A = Atlas(d, c; tol=1e-8)
    @test A(3.01; sheet=:data) ≈ exp(0.01)
    @test isnothing(germ_domain(c))
    @test error_at(A, 3.01) ≈ errorprofile(c.approximant)(0.01/0.5)
    # Distinct poles, with two copies of the smaller eigenvalue.
    λ = [1//2, 1//4, 1//4]
    d = moment_problem([sum(λ .^ k) for k in 1:4])
    a = build(PadeKernel(1, 2), d)
    @test a.q[1:3] == [1, 3//4, 1//8]
    @test a.p[1:2] == [1, 3//8]
    @test a(2//1) == sum(x -> x / (1 + 2x), λ)
    @test jet(moment_problem(UInt[1, 2]))[1] == -2
end
