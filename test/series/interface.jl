# Costs, types and failures.

# Interpreted code allocates, so what is measured lives in a module of its own.
module SeriesMeasured

    using PadeTaylor

    # Every in-place operation once. A top-level function, so that calls are static.
    function everything!(x, y, u, v, a, b)
        PadeTaylor.mul!(x, a, b)
        PadeTaylor.sqr!(x, a)
        PadeTaylor.div!(x, a, b)
        PadeTaylor.inv!(x, a)
        PadeTaylor.exp!(x, a, u)
        PadeTaylor.sincos!(x, y, a, u)
        PadeTaylor.sinhcosh!(x, y, a, u)
        PadeTaylor.tan!(x, a, u, v)
        PadeTaylor.tanh!(x, a, u, v)
        PadeTaylor.log!(x, a)
        PadeTaylor.sqrt!(x, a)
        PadeTaylor.pow!(x, a, real(eltype(a))(0.3))
        PadeTaylor.rescale!(x, a, real(eltype(a))(0.3))
        PadeTaylor.affine!(x, real(eltype(a))(0.3), real(eltype(a))(0.1))
        return nothing
    end
    bytes(x, y, u, v, a, b) = @allocated everything!(x, y, u, v, a, b)

    objects(f::F, v, k) where {F} = (f(v, v, k); @allocations f(v, v, k))
    quotient(a, b, k) = PadeTaylor.divcoeff(a, b, a, k)

end

module SeriesInterface

    using PadeTaylor, Test
    using ..Types

    using ..SeriesMeasured: bytes, objects, quotient

    # Glue code runs once, so it is interpreted and not compiled.
    Base.Experimental.@compiler_options compile = min optimize = 0 infer = false

    # oracle: exact zero bytes, once compiled
    @testset "No allocation in $T" for T in (Float64, ComplexF64)
        n = 30
        a = T[1 / (k + 1)^2 for k in 0:n]
        b = T[1 / (k + 2) for k in 0:n]
        x, y, u, v = (similar(a) for _ in 1:4)
        bytes(x, y, u, v, a, b)
        @test bytes(x, y, u, v, a, b) == 0
    end

    # oracle: exact number of heap objects is the same at every order
    @testset "BigFloat allocations do not grow with the order" begin
        a = [1 / big(k + 1) for k in 0:200]
        c = a .+ im
        @test objects(PadeTaylor.mulcoeff, a, 5) == objects(PadeTaylor.mulcoeff, a, 200)
        @test objects(quotient, a, 5) == objects(quotient, a, 200)
        @test objects(PadeTaylor.mulcoeff, c, 5) == objects(PadeTaylor.mulcoeff, c, 200)
    end

    # `@inferred` says the same but takes a second to compile.
    inferred(f, arguments...) = Base.promote_op(f, map(typeof, arguments)...)
    # oracle: exact inferred types
    @testset "Type stability" begin
        a = Series([0.5, 1.0, 2.0])
        for f in (inv, sqrt, log, exp, sin, cos, tan, sinh, cosh, tanh, atan, asin, derivative, integral, sincos)
            T = inferred(f, a)
            @test T == (f === sincos ? NTuple{2, Series{Float64}} : Series{Float64})
        end
        @test inferred(Base.literal_pow, ^, a, Val(3)) == inferred(^, a, 0.5) == Series{Float64}
        @test inferred(/, a, Series([1, 2, 3])) == Series{Float64}
        @test inferred(rescale, a, 1.0im) == Series{ComplexF64}
        @test inferred(affine, a, 2, 1.0f0) == Series{Float64}
        @test inferred(/, Series([1, 2]), Series([3, 4])) == Series{Float64}
    end

    # oracle: exact the documented exception for each operation without an answer
    @testset "Typed failures" begin
        t = Series([0, 1, 0, 0] .// 1)
        o = zero(t)
        S = PadeTaylor
        says(f, E, words...) = try
            f()
            false
        catch err
            err isa E && err isa AnalysisError && all(w -> occursin(w, sprint(showerror, err)), words)
        end
        @test says(() -> 1 / t, SingularSeries, "pole of order 1")
        @test says(() -> t / t^2, SingularSeries, "pole of order 1")
        @test says(() -> t / o, SingularSeries, "every known coefficient is zero")
        @test says(() -> inv(o), SingularSeries, "every known coefficient is zero")
        @test says(() -> sqrt(t), SingularSeries)
        @test says(() -> t^(1 // 2), SingularSeries)
        @test says(() -> log(t), SingularSeries)
        @test says(() -> exp(1 + t), NotRepresentable, "exp")
        @test says(() -> sqrt(2 + t), NotRepresentable, "sqrt")
        @test says(() -> sqrt(Series([-1.0, 1.0])), NotRepresentable, "sqrt")
        @test says(() -> log(Series([-1.0, 1.0])), NotRepresentable, "log")
        @test says(() -> compose(t, 1 + t), SingularSeries, "constant term")
        @test says(() -> reversion(t^2), SingularSeries, "branch point")
        @test says(() -> derivative(Series([1])), SingularSeries)
        @test_throws DimensionMismatch S.mul!(zeros(4), zeros(3), zeros(4))
        v = ones(4)
        @test_throws ArgumentError S.mul!(v, v, ones(4))
        @test_throws ArgumentError Series(Int[])
    end

    # oracle: exact strings and container laws
    @testset "Series as a container" begin
        a = Series([1, 0, -3])
        @test sprint(show, a) == "1 - 3t² + O(t³)"
        @test order(a) == 2 && length(a) == 3 && collect(a) == [1, 0, -3] && a[2] == -3 && a[1:2] == [0, -3]
        @test_throws BoundsError a[3]
        @test valuation(Series([0, 0, 5])) == 2 && valuation(Series([0, 0])) == 2
        @test a(2) == -11 && a + 1 == Series([2, 0, -3]) && 2a - a == a
        @test order(a + Series([1, 1])) == 1
    end

    # By equality, with the formulae of the docstrings and the counts proved in Lean.
    # oracle: law `Series.count_mul`, `count_skip`, `count_sq`, `count_sqrt`
    @testset "Operation counts" begin
        S = PadeTaylor
        like(v) = similar(v)
        unit(n) = [big(2k + 3) // (k + 3) for k in 0:n]
        null(n) = [big(3k) // (k + 2) for k in 0:n]
        square(n) = (n + 2)^2 ÷ 4
        square_sums(n) = n^2 ÷ 4 + 2n - min(n, 2)
        @testset "order $n" for n in (0, 1, 2, 3, 4, 7, 12, 31)
            h = n * (n + 1) ÷ 2
            l = n * (n - 1) ÷ 2
            a, b, z = unit(n), unit(n) .+ 1 // 7, null(n)
            a[1] = 1
            @test counting((a, b) -> S.mul!(like(a), a, b), a, b) == (h + n + 1, 0, 0, h)
            @test counting(a -> S.sqr!(like(a), a), a) == (square(n), 0, 0, square_sums(n))
            @test counting((a, b) -> S.div!(like(a), a, b), a, b) == (h, 0, n + 1, h)
            @test counting(b -> S.inv!(like(b), b), b) == (h, 0, n + 1, h)
            @test counting(a -> S.log!(like(a), a), a) == (l, 2n, n, l)
            @test counting(a -> S.sqrt!(like(a), a), a) == (n^2 ÷ 4, 0, n, square_sums(n))
            @test counting(a -> S.pow!(like(a), a, 2 // 3), a) == (h, n * (n + 3) ÷ 2, n, l)
            @test counting(z -> S.exp!(like(z), z, like(z)), z) == (h, 2n + 1, 0, l)
            @test counting(z -> S.sincos!(like(z), like(z), z, like(z)), z) == (2h, 3n + 1, 0, n^2)
            @test counting(z -> S.sinhcosh!(like(z), like(z), z, like(z)), z) == (2h, 3n + 1, 0, n^2 - n)
            @test counting(z -> S.tan!(like(z), z, like(z), like(z)), z)[1:3] == (h + square(n), 2n + 1, 0)
            @test counting(z -> S.rescale!(like(z), z, 3 // 2), z) == (0, n, 0, 0)
            @test counting(z -> S.affine!(copy(z), 1, 3 // 2), z) == (0, h + n, 0, h)
            @test counting((a, z) -> compose(Series(a), Series(z)), a, z)[1] == n * (n + 1) * (n + 2) ÷ 6
            n > 0 && @test counting(z -> reversion(Series(z)), z)[1] == n * (n^2 - 1) ÷ 6 + n
        end
    end

end
