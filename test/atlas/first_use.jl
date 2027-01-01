# What a new user meets first.
@testset "the code of DESIGN.md, \"Intended shape of use\"" begin
    text = read(joinpath(@__DIR__, "..", "..", "DESIGN.md"), String)
    code = match(r"Intended shape of use:\s*```julia\n(.*?)```"s, text).captures[1]
    sandbox = Module()
    Base.include_string(sandbox, code)
    A, B = Base.invokelatest(getfield, sandbox, :A), Base.invokelatest(getfield, sandbox, :B)
    box = Box(-10 - 10im, 10 + 10im)
    Base.invokelatest() do
        @test iscovered(A, box) && iscovered(B, box)
        @test length(A) < 1500 && length(B) < 1500 # with the old defaults it ran out of accuracy after 600 and did not end
        @test all(d -> d.defect <= d.error, defects(A))
        @test all(d -> d.defect <= d.error, compare(A, B))
        @test length(poles(A)) >= 100
    end
end

@testset "growth says when the errors of its germs are used up" begin
    eq = ODE((z, u, du) -> 6u^2 + z; order = 2)
    A = Atlas(eq, Germ(0.0im, (0.0, 1.8518)); tol = 1e-10, germ_tol = 1e-13, kernel = PadeKernel(15, 15))
    r = cover!(A, Box(-10 - 10im, 10 + 10im))
    @test !iscovered(r) && r.reason == :exhausted
    @test r.added + r.rejected < 50_000
end

@testset "an atlas prints in every way" begin
    eq = ODE((z, u, du) -> 6u^2 + z; order = 2)
    A = Atlas(eq, Germ(0.0im, (0.0, 1.8518)))
    for x in (A, Atlas(), Atlas(eq, Germ(big(0.0im), (big(0.0), big(1.8518))))), f in (repr, string, x -> repr("text/plain", x), x -> repr(x; context = :limit => true))
        @test startswith(f(x), "Atlas(")
    end
    @test all(x -> repr(x) isa String && repr("text/plain", x) isa String, ([A], (A, 1), A[1], poles(A), defects(A), cover!(A, 0.0im)))
end

@testset "the code of the README" begin
    text = read(joinpath(@__DIR__, "..", "..", "README.md"), String)
    code = match(r"```julia\n(using PadeTaylor.*?)```"s, text).captures[1]
    printed = split(match(r"The last four lines give\s*```\n(.*?)\n```"s, text).captures[1], '\n')
    lines = filter(!isempty, split(strip(code), '\n'))
    sandbox = Module()
    Base.include_string(sandbox, join(lines[1:(end - 4)], '\n'))
    number(s) = Meta.eval(Meta.parse(s))
    for (line, line_printed) in zip(lines[(end - 3):end], printed)
        x = Base.invokelatest(Base.include_string, sandbox, line)
        # The stated error, the second of them, changes with the charts
        occursin("error", line) ? (@test x < 1e-13) : @test abs(x - number(line_printed)) <= 1e-12 * max(1, abs(x))
    end
end
