# The coordinate τ of Painlevé VI, its sheets, and general solutions on them. The large runs are examples/pvi_surface.jl,
# examples/pvi_generic_surface.jl and examples/piii_pv_surface.jl, and this reads the oracles of those.
using PadeTaylor: chordal, chordal_error_at, homogeneous
include("../../../examples/oracles/picard.jl")
include("../../../examples/oracles/paths.jl")
const M = Modular()

@testset "the coordinate τ" begin
    setprecision(BigFloat, 256) do
        for z in (big"0.4" + big"0.3" * im, big"-2.0" + big"0.1" * im, big"3.0" - big"1.5" * im)
            τ = locate(M, z)
            @test abs(position(M, τ) - z) < 1e-70
            h = big"1e-25"
            @test abs((position(M, τ + h) - position(M, τ - h)) / 2h - speed_at(M, τ)) < 1e-45
            w, dw = PathOracle.lambda(τ) # Arb's theta functions
            @test abs(w - z) < 1e-70 && abs(dw - speed_at(M, τ)) < 1e-68
            # A loop leads to another τ over the same z, and back
            for k in (1, -1, 2, -2)
                t = turn(M, τ, (k,))
                @test abs(t - τ) > 0.01 && abs(position(M, t) - z) < 1e-65
                @test abs(turn(M, t, (-k,)) - τ) < 1e-70
            end
        end
    end
end

@testset "the sheets on the disc" begin
    words = disc_sheets(0.2)
    @test length(words) == 41 && allunique(words) && issubset(SheetWord.([[1], [-1], [2], [-2]]), words)
    for w in words, τ in (0.1 + 1.1im, -0.7 + 0.8im, 0.5 + 0.6im)
        t, word = unturn(M, turn(M, τ, w.letters))
        @test word == w.letters && abs(t - τ) < 1e-10
    end
    @test unturn(M, 1.0 + 1.0im) == (1.0 + 1.0im, Int[]) # a side belongs to the sheet at hand
end

@testset "no ground beyond the cusps" begin
    parts = Painleve._sheet_region(Float64, 2.0).parts
    touches(b) = any(Painleve._in_sheet(complex(x, y), 2.0) for x in range(b.x0, b.x1; length=9), y in range(b.y0, b.y1; length=9))
    @test all(touches, parts)
    points = [complex(x, y) for x in range(-1, 1; length=201), y in range(0.01, 2; length=200)]
    @test all(τ -> any(b -> τ in b, parts), filter(τ -> Painleve._in_sheet(τ, 2.0), points))
end

@testset "Painlevé VI against Picard, turns about 0, 1 and ∞" begin
    setprecision(BigFloat, 256) do
        p = PicardOracle.Picard(big"0.37" + big"0.21" * im, big"0.23" - big"0.34" * im)
        z = big"0.4" + big"0.3" * im
        u, v = PicardOracle.state(p, locate(M, z))
        words = SheetWord.([[1, 1], [-2, -2], [1, 2], [-1, -1, -1, -1]]) # the last stalled when boxes beyond the cusps counted
        S = pvi_surface(PVI(0, 0, 0, 1 // 2), z, (u, v / speed_at(M, locate(M, z))); words)
        @test length(S) == 10
        for (w, A) in S.sheets, τ in (0.1 + 1.1im, -0.7 + 0.8im, 0.5 + 0.6im)
            d = chordal(big.(homogeneous(A, τ)), PicardOracle.pair(p, turn(M, big(τ), w.letters)))
            @test d <= chordal_error_at(A, τ) < 1e-12
        end
        s = seams(S)
        @test length(s) > 50 && all(x -> x.defect <= x.error, s)
    end
end

@testset "generic Painlevé $N on two turns" for N in (3, 5)
    setprecision(BigFloat, 128) do
        ps = (0.25 + 0.5im, -0.75 + 0.125im, 0.75 + 0.5im, -1 + 0.25im)
        ζ, state = 0.125 + 0.25im, (0.75 + 0.5im, 0.25 - 0.375im)
        q = incoordinate((N == 3 ? PIII : PV)(ps...), Exponential())
        A = Atlas(ODE(q), Germ(ζ, state); kernel=PadeKernel(20, 20), tol=1e-12, germ_tol=1e-23, scale=1.0)
        @test iscovered(cover!(A, Box(-1.0, 1.0, -6.5, 6.5)))
        @test all(x -> x.defect <= x.error, defects(A))
        e = PathOracle.Equation{N}(big.(complex.(ps)))
        n = PathOracle.node(e, big(ζ), big.(state)...)
        for t in (0.9 + 6.2im, -0.5 - 6.3im, 0.4 + 2.0im)
            u = first(PathOracle.state(PathOracle.walk(e, n, big(t)), big(t)))
            @test chordal(homogeneous(A, t), (u, one(u))) <= chordal_error_at(A, t) < 1e-11
        end
    end
end

@testset "Generic parameters at a loose tolerance" begin
    # Next to the cusps at ±1 the germs of a disc that lead on may be deep inside it, with the others too close to a value at which the equation divides.
    e = PVI(0.125 + 0.05im, -0.1 + 0.1im, 0.1 - 0.05im, 0.3 + 0.05im)
    w = SheetWord([-1, -2, -1, -2, -1])
    S = pvi_surface(e, 0.4 + 0.3im, (0.5 + 0.2im, 0.4 - 0.1im); words = [w], height = 4, tol = 1e-6, germ_tol = 1e-20, kernel = PadeKernel(16, 16))
    F = pvi_surface(e, 0.4 + 0.3im, (0.5 + 0.2im, 0.4 - 0.1im); words = [w], height = 4)
    zs = [complex(-2 + 4mod(k * 0.7548776662466927, 1), -2 + 4mod(k * 0.5698402909980532, 1)) for k in 1:60]
    @test all(z -> chordal(homogeneous(S, z; sheet = w), homogeneous(F, z; sheet = w)) <= chordal_error_at(S, z; sheet = w) + chordal_error_at(F, z; sheet = w) + 1e-9, zs)
end
