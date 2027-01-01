using Nemo: contains_zero, radius, AcbField
@testset "Recessive bases and the PII cubic" begin
    @test all(contains_zero, stokes(PII(0),0,(0,0)))
    s = stokes(PII(1//5),0,(1//7,1//11))
    K = AcbField(256)
    @test contains_zero(sum(s)+prod(s)-2K(im)*sinpi(K(1//5)))
    @test maximum(x -> radius(real(x))+radius(imag(x)), s) < 1//big(10)^30
    @test_throws DomainError ablowitz_segur(1)
    @test_throws DomainError stokes(PII(0),10,(2,3);radius=1)
end
