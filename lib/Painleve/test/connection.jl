using Nemo: contains_zero, radius, AcbField
@testset "Recessive bases and the PII cubic" begin
    @test all(contains_zero, stokes(PII(0),0,(0,0)))
    s = stokes(PII(1//5),0,(1//7,1//11))
    K = AcbField(256)
    @test contains_zero(sum(s)+prod(s)-2K(im)*sinpi(K(1//5)))
    @test maximum(x -> radius(real(x))+radius(imag(x)), s) < 1e-30
    @test_throws DomainError ablowitz_segur_connection(1)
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

@testset "Critical powers, two sheets and oscillating infinity" begin
    c = CriticalChart(PV(0,0,0,0),1//2,1)
    K = AcbField(256)
    t = big"1e-12"
    for j in 0:1
        a = (-1)^j*sqrt(K(t))/4
        f = critical_state(c,t;turns=j,order=12)
        @test contains_zero(f.value-((1+a)/(1-a))^2)
        @test contains_zero(f.scaled_derivative-2a*(1+a)/(1-a)^3)
    end
    @test_throws DomainError critical_state(c,1)
    @test_throws DomainError CriticalChart(PIII(1,2,3,4),-1,1)
    for ρ in (0,-1//3)
        f = critical_state(CriticalChart(PIII(1,0,0,0),ρ,1),t)
        x = exp(K(ρ)*log(K(t)))
        @test contains_zero(f.value-x/(1-K(t)*x/(2*(1+ρ)^2))^2)
    end
    p = ablowitz_segur_connection(3//4)
    a = pii_oscillatory(-48,p.d,p.phase;order=24)
    b = pii_oscillatory(-48,p.d,p.phase;order=32)
    @test contains_zero(a.value-b.value) && radius(a.value) < 1e-30
    @test contains_zero(a.derivative-b.derivative) && radius(a.derivative) < 1e-30
end

@testset "A critical chart seeds continuation" begin
    c = CriticalChart(PIII(1,0,0,0),1//2,1)
    g = germ_at(c,big"1e-10")
    @test 0 < g.error < 1e-45
    @test abs(g.state[1]-sqrt(g.z)/(1-2g.z*sqrt(g.z)/9)^2) <= g.error
end

@testset "McCoy–Tang Bose gas sigma form" begin
    @test_throws DomainError mccoy_tang(1)
    f = pv_bose_sigma(80,3)
    y,u,v = f.value,f.derivative,f.second
    @test contains_zero(1600v^2-(y-80u+1)*(u^2-y+80u))
    @test radius(y)<1e-35
end

@testset "Independent complex PII waves" begin
    K = AcbField(256)
    s = (K(-3//4),K(3//4),K(0))
    p = pii_waves(s)
    r = pii_wave_state(PII(0),48,p;order=36)
    a = ablowitz_segur_connection(3//4)
    f = pii_oscillatory(-48,a.d,a.phase;order=40)
    @test contains_zero(r.value-f.value) && contains_zero(r.derivative-f.derivative)
    @test radius(real(r.value)) < 1e-32
    @test_throws DomainError pii_waves((K(-1),K(1),K(0)))
    # Exact inhomogeneous rational solution. Both waves vanish.
    q = pii_wave_state(PII(1),48+im/32,pii_waves((K(0),K(0),K(0)));order=12)
    @test contains_zero(q.value+1/q.z) && contains_zero(q.derivative-1/q.z^2)
end

@testset "PI and PIV wave normal forms" begin
    K = AcbField(256)
    s = (K(im),K(im),K(0),K(0),K(im))
    p = pi_wave_state(48,pi_waves(s);order=24)
    @test radius(real(p.value)) < 1e-24
    @test abs(real(p.value)+sqrt(K(8))) < 1e-3
    r = piv_wave_state(PIV(0,-2//9),24,0,0;order=6)
    @test contains_zero(r.value-16)
    @test contains_zero(r.derivative+K(2//3))
end

@testset "Local inverses at a distant germ" begin
    # Zero nonlinear solution and zero waves on the nonzero PIV background.
    t = -big"48.0"
    g = Germ(t,(zero(t),zero(t)))
    @test all(contains_zero,wave_stokes(PII(0),g;order=12,tol=big"1e-18"))
    h = Germ(t,(-2t/3,-big"2.0"/3);error=big"1e-60")
    w = piv_waves(PIV(0,-2//9),h;order=12,tol=big"1e-18")
    @test contains_zero(w.plus) && contains_zero(w.minus)
end

@testset "Constant irregular ends of PIII and PV" begin
    r = piii_wave_state(PIII(1,-1,-1,1),250,0,0;order=12)
    @test contains_zero(r.value-1) && contains_zero(r.derivative)
    q = pv_wave_state(PV(1,-1,0,-2),250,0,0;order=12)
    @test contains_zero(q.value+1) && contains_zero(q.derivative)
end

@testset "Rotated projections of the multiplier varieties" begin
    K = AcbField(256)
    # A rotated Hastings–McLeod triple loses the (1,3) projection.
    s = (-1,0,1)
    @test Painleve._regular_indices(PII(0),K.(s)) == (1,2)
    @test contains_zero(pii_waves(s).minus)
    # The default (3,4) PI pair is singular for this rotation.
    r = (0,0,im,im,im)
    @test Painleve._regular_indices(PI(),K.(r)) == (1,2)
    @test contains_zero(pi_waves(r;ray=1).plus)
end

@testset "Hastings–McLeod barriers" begin
    @test_throws DomainError hastings_mcleod_left(-1)
    f = hastings_mcleod_left(-36)
    g = hastings_mcleod_left(-36;order=26)
    @test contains_zero(f.value-g.value) && contains_zero(f.derivative-g.derivative)
    @test radius(f.derivative)<1e-45
end

@testset "Validated pole charts" begin
    # q = 1/z² and q = 1/z are exact solutions in the elliptic
    # degeneration and in PII(−1), respectively.
    c = elliptic_disc(0,0,0;order=24)
    @test 0 in reciprocal_enclosure(c,0)
    @test 1024 in enclosure(c,1//32)
    @test only(singularities(c)).multiplicity==2
    g = Germ(1//128,(128,-16384))
    a = makechart(PoleDisc(;order=36),ODE(PII(-1)),g)
    @test 0 in a
    @test -128 in enclosure(a,-1//128)
    @test abs(only(singularities(a)).location)<=only(singularities(a)).error
    @test chordal_error_at(a,0) < 1e-20
    @test_throws DomainError pole_disc(PV(0,1,2,3),2,0)
    @test_throws DomainError pole_disc(PIII(0,2,0,3),2,0)
end

@testset "Two banks of the decay sector" begin
    e = PII(0)
    s = (-1//3,1//3,0)
    a = tronquee_state(e,48,s;bank=:upper)
    b = tronquee_state(e,48,s;bank=:lower)
    @test contains_zero(a.value-b.value) && contains_zero(a.derivative-b.derivative)
    @test_throws DomainError tronquee_state(e,48,(0,1,-1))
end

@testset "Lateral amplitude maps" begin
    s = pii_left_stokes(0,0)
    @test all(contains_zero,s .- (-1,1,0))
    h = 2//7+im//9
    @test contains_zero(pii_left_amplitude(1//3,pii_left_stokes(1//3,h))-h)
    @test_throws DomainError pii_left_stokes(1//2,h)
    P = piv_tronquee_products(1//3,-2//9,h)
    @test contains_zero(piv_tronquee_amplitude(1//3,-2//9,P)-h)
    @test all(contains_zero,P[2:3])
    @test all(contains_zero,piv_tronquee_products(-1,0,h))
    @test_throws DomainError piv_tronquee_amplitude(-1,0,P)
end

@testset "Signed small PIV branches" begin
    h = 2//7+im//9
    for c in (1//3,-1//3)
        p = piv_small_products(1//4,c,h)
        @test contains_zero(piv_small_amplitude(1//4,c,p)-h)
        @test contains_zero(p[1]*p[3]-p[2]*p[4])
    end
    @test all(contains_zero,piv_small_products(2,1,0))
end

@testset "Diagonal PIV amplitudes" begin
    h = 2//7+im//9
    p = piv_diagonal_products(1//4,-2//9,h)
    @test contains_zero(piv_diagonal_amplitude(1//4,-2//9,p)-h)
    @test contains_zero(p[1]*p[3]-p[2]*p[4])
    @test all(contains_zero,piv_diagonal_products(0,-2//9,0) .+ 1)
end

@testset "Validated angular transport on the log cover" begin
    c = CriticalChart(PIII(0,0,0,0),1//2,2)
    a = critical_angular_state(c,1//16;from=1,steps=24)
    @test contains_zero(a.value-1//2)
    @test contains_zero(a.derivative-4)
    @test a.panels>0
    @test radius(real(a.value))<1e-12
end

@testset "Whole certified continuation" begin
    # q=1/z, q″=2q³+zq−1. Starting on the ordinary branch,
    # force growth across the pole and read on the other side.
    eq = ODE(PII(-1))
    g = Germ(Complex{BigFloat}(1), (one(BigFloat),-one(BigFloat)))
    m = CertifiedContinuation(;order=48,digits=32,radius=1//2)
    B = Atlas(eq,g;maker=m,tol=big"1e-10")
    @test iscovered(cover!(B,Segment(complex(big"1.0"),complex(big"-0.5"));maxcharts=80))
    p = only(poles(B))
    @test abs(p.location)<=p.error<1e-10
    @test -2 in enclosure(B[owner(B,-1//2)],-1//2)
    @test B[owner(B,0)].approximant isa Painleve._PoleModel
    @test 0 in reciprocal_enclosure(B[owner(B,0)],0)
end

@testset "PI elliptic interior" begin
    L = pi_elliptic_parameters((im,im,0,0,im))
    @test 0.49818 < L.A < 0.49819
    @test contains_zero(L.shift+parent(L.τ)(im)*L.H/2)
    p = pi_elliptic_pole(L,big(10)^36;row=1)
    @test p.multiplicity==2 && contains_zero(imag(p.position))
    @test radius(real(p.position))+radius(imag(p.position)) < 1//big(10)^38
    a = pi_elliptic_read(big(10)^38*L.Ω,L)
    @test contains_zero(a.slope) && abs(a.slope)<1//big(10)^30
    @test_throws DomainError pi_elliptic_parameters((im,0,0,im,im))
end

@testset "Transport the marked Boutroux cycles" begin
    s = (im,im,0,0,im)
    M = pi_boutroux(s,1//8)
    @test 0.49500<real(M.A)<0.49501
    @test -0.08368<imag(M.A)<-0.08367
    K = parent(M.A)
    @test contains_zero(M.Jc*M.Ω-M.JΩ*M.c-8K(im)*M.λ*Painleve._pi(M.Ω)/5)
    @test contains_zero(real(M.JΩ)) && contains_zero(real(M.Jc))
    @test all(contains_zero,pi_boutroux_stokes(M).-s)
    a = pi_boutroux_state(big(10)^37,M)
    @test radius(real(a.slope))+radius(imag(a.slope))<1//big(10)^30
    p = pi_boutroux_pole(M,big(10)^37)
    @test p.multiplicity==2 && p.shift_error<1//big(10)^31
    @test_throws DomainError pi_boutroux(s,1)
end

@testset "Homogeneous PII in an elliptic sector" begin
    s = (-1//2,1//2,0)
    φ = 5*Painleve._pi(AcbField(256)(0))/6
    L = pii_boutroux(s,φ)
    @test all(contains_zero,pii_boutroux_stokes(L).-s)
    a = pii_boutroux_state(big(10)^39,L)
    b = pii_boutroux_state(big(10)^39,pii_boutroux(s,-φ))
    @test radius(real(a.slope))+radius(imag(a.slope))<1//big(10)^30
    @test contains_zero(a.value-conj(b.value))
    p = pii_boutroux_pole(L,big(10)^37)
    @test p.multiplicity==1 && p.residue == -1
    @test radius(real(p.position))+radius(imag(p.position))<1//big(10)^40
    @test_throws DomainError pii_boutroux((-1,1,0),φ)
end

@testset "Forced PII in an elliptic sector" begin
    K = AcbField(256)
    φ = 5*Painleve._pi(K(0))/6
    for α in (1//5,1//2,im//8)
        s = (-K(1//2),K(1//2),8K(im)*sinpi(K(α))/3)
        L = pii_boutroux(PII(α),s,φ)
        @test all(contains_zero,pii_boutroux_stokes(L).-s)
        a = pii_boutroux_state(big(10)^39,L)
        @test radius(real(a.slope))+radius(imag(a.slope))<1//big(10)^30
        J = pii_boutroux(PII(α),s,-φ)
        @test all(contains_zero,pii_boutroux_stokes(J).-s)
        p = pii_boutroux_pole(J,big(10)^37)
        @test radius(real(p.position))+radius(imag(p.position))<1//big(10)^40
    end
end

@testset "PIV action periods and marked third-period pole" begin
    L = piv_boutroux_lattice(1//4)
    @test 0.23292<real(L.A)<0.23293 && -0.10470<imag(L.A)<-0.10469
    p,w = Painleve._elliptic_point(L,L.b/3)
    @test contains_zero(p-L.λ^2/3) && contains_zero(w+L.λ^3*L.A)
    @test contains_zero(L.a*L.Jb-L.b*L.J-4*parent(L.A)(im)*L.λ*Painleve._pi(L.A))
end

@testset "PIV elliptic constants" begin
    e = PIV(1//4,-2//9)
    s = stokes(e,1,(3//4,-1//4))
    L = piv_boutroux(e,s,1//4)
    @test all(contains_zero,piv_boutroux_products(L).-s.products[2:3])
    a = piv_boutroux_state(big(10)^40,L)
    @test radius(real(a.correction))+radius(imag(a.correction))<1//big(10)^30
    @test -0.59614<real(a.scaled)<-0.59613
    M = piv_boutroux(e,s,1//4;ray=1)
    t = stokes(PIV(-1//4,-2//9),-im,(-3im//4,-1//4))
    @test all(contains_zero,piv_boutroux_products(M).*M.twist.-t.products[2:3])
    for residue in (-1,1)
        p = piv_boutroux_pole(M,big(10)^40;residue)
        @test radius(real(p.position))+radius(imag(p.position))<1//big(10)^50
        @test p.residue==residue && p.multiplicity==1
    end
end

@testset "PV angular transfer from a spiral" begin
    e = PV(1//8,-1//8,1//3,-1//2)
    c = CriticalChart(e,1-im//4,32)
    t = big(1)//big(10)^40
    a = critical_angular_state(c,t;from=13,turns=12,steps=48,order=12)
    b = critical_state(c,t;turns=12,order=12)
    @test contains_zero(a.offset-b.offset)
    @test contains_zero(a.derivative-b.derivative)
end

@testset "Legendre elliptic limits of III and V" begin
    for (e,z,v,third) in ((PIII(1//2,-1//3,4,-4),.125,(1.25,0.5im),true),
                          (PV(1//8,-1//8,1//3,-1//2),1,(-1.,.125),false))
        data = monodromy_data(e,z,v)
        L = third ? piii_boutroux(e,data,1//2) : pv_boutroux(e,data,1//2)
        @test all(contains_zero,legendre_coordinates(L).-L.coordinates)
        @test contains_zero(real(L.λ*L.Ea)) && contains_zero(real(L.λ*L.Eb))
        @test 0.21184<real(L.A)<0.21185
        if !third
            # One positive half-turn carries the left meridian to the
            # right one. Use the actual loops to check the shear power.
            K = AcbField(256)
            S = (K(1),K(0),data.infinity[1],K(1))
            M,N = map(t->Painleve._conjugate(S,t),data.loops)
            rotated = Painleve._conjugate(Painleve._inv2(N),M)
            P,h = pv_boutroux(e,data,-1//2;ray=1).coordinates
            @test contains_zero(P-N[3]*rotated[2]) && contains_zero(h-N[1])
            P,h = pv_boutroux(e,data,-1//2;ray=-1).coordinates
            rotated = Painleve._conjugate(M,N)
            @test contains_zero(P-rotated[3]*M[2]) && contains_zero(h-rotated[1])
        end
    end
end

@testset "Matching on the zero section of complete PIII" begin
    # The upper and lower graphs use opposite triangular factors.
    # This compares direct spectral data to the scalar periods. The
    # leading off-diagonal product differs by 1 from the diagonal one.
    K = AcbField(256)
    e = PIII(1//2,-1//3,4,-4)
    for φ in (1//2,-1//2)
        L = Painleve._legendre_lattice(φ,256)
        X = 32L.λ
        D = K(1//4,-1//8)
        d = Painleve._third_zero(X/8,2-4L.A-4D/X,K(1//12),K(9//8);bits=256)
        T = piii_boutroux(e,d,φ)
        P,g = T.coordinates./legendre_coordinates(T;shift=X,offset=D)
        @test abs(P-1)<1//200 && abs(g-1)<1//25
    end
end
