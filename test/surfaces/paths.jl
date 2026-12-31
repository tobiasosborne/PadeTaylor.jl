using PadeTaylor
using Test

@testset "Lineage in a punctured plane" begin
    B = PuncturedPlane([0, 1])
    x = 0.5
    p, q = lasso(x, 0), lasso(x, 1)
    u, v = sheetword(B, p), sheetword(B, Polyline(q))
    @test u == SheetWord([1])
    @test v == SheetWord([2])
    @test sheetword(B, reverse(p)) == inv(u)
    @test isone(sheetword(B, vcat(p, q, reverse(q), reverse(p))))
    w = sheetword(B, vcat(p, q, reverse(p), reverse(q)))
    @test w == u * v * inv(u) * inv(v)
    @test !isone(w) && winding(w, 1) == winding(w, 2) == 0
    @test sheetword(B, [-1 - im, -im, -2im, 2 - im]) == u * v
    @test isone(sheetword(B, [2 - im, 1 - im, 2 - im]))
    @test sheetword(B, [2 - im, -1 - im]) == inv(u * v)
    @test sheetword(B, lasso(x, 0; turns = -2, radius = 0.1)) == inv(u * u)
    @test sheetword(B, [x, x]) == SheetWord()
    @test_throws DomainError sheetword(B, [-1, 2])
    @test_throws DomainError sheetword(B, [1])
    @test_throws DomainError sheetword(B, [1im, -1im])
    @test_throws ArgumentError PuncturedPlane([0, 0])
    @test_throws ArgumentError PuncturedPlane([0, 1]; direction = 1)
    @test_throws ArgumentError lasso(x, x)
    @test sheetword([0im, im], lasso(0.5im, im)) == v
    @test sheetword(B, [-1 + im * nextfloat(0.0), 2 + im * nextfloat(0.0)]) == SheetWord()
end

@testset "Logarithmic uniformisation" begin
    φ = LogCoordinate(1, -2)
    @test from_local(φ, φ(2im)) ≈ 2im
    @test φ(2) ≈ -4π*im
    @test inv(φ)(1.75im) == 1 + exp(1.75im)
    @test local_derivative(φ, 2im) ≈ inv(2im - 1)
    @test_throws CoordinateSingularity φ(1)
end
