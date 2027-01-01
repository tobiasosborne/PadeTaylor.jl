using Nemo: contains_zero, radius, AcbField
@testset "Recessive bases and the PII cubic" begin
    @test all(contains_zero, stokes(PII(0),0,(0,0)))
    s = stokes(PII(1//5),0,(1//7,1//11))
    K = AcbField(256)
    @test contains_zero(sum(s)+prod(s)-2K(im)*sinpi(K(1//5)))
    @test maximum(x -> radius(real(x))+radius(imag(x)), s) < 1e-30
    @test_throws DomainError ablowitz_segur(1)
    @test_throws DomainError stokes(PII(0),10,(2,3);radius=1)
end

@testset "The two markings of PIII" begin
    # Positive real time is on the negative axis of the reciprocal phase.
    # The lift, and therefore the connection invariant, must be continuous.
    e = PIII(1//5,1//3,1,-1)
    x = big"0.5"
    state = (big"0.75",big"0.2")
    d = monodromy_data(e,x,state;bits=160)
    z = x + big"0.015625"*im
    p = liftpath(ODE(e),[x,z],state;punctures=(0,),order=80,tol=big"1e-65")
    g = monodromy_data(e,z,p.state;bits=160)
    @test all(contains_zero,d.invariants .- g.invariants)
    @test maximum(x -> radius(real(x))+radius(imag(x)), g.invariants) < 1e-25
end
