using Pkg
using Test
using Markdown

const ROOT, MODE, REPORT = ARGS
const JULIA_CHECKS = (
    "Julia tests", "Aqua", "Formatter", "Test oracles", "Export docstrings",
)

function record(fields...)
    open(REPORT, "a") do io
        println(io, join(fields, '\t'))
    end
    return
end

function check(run, name)
    started = time_ns()
    status = try
        Base.invokelatest(run)
    catch err
        Base.showerror(stderr, err, catch_backtrace())
        println(stderr)
        false
    end
    record("check", name, status ? "PASS" : "FAIL", (time_ns() - started) / 1.0e9)
    return status
end

function julia_files(directories)
    return sort!(
        [
            joinpath(dir, file) for top in directories if isdir(joinpath(ROOT, top))
                for (dir, _, files) in walkdir(joinpath(ROOT, top))
                for file in files if endswith(file, ".jl")
        ]
    )
end

function test_results(run, title)
    try
        report = @testset "$title" begin
            run()
        end
        counts = Test.get_test_counts(report)
        if counts isa Tuple # Julia 1.10
            return counts[1] + counts[5], 0
        end
        return counts.passes + counts.cumulative_passes, 0
    catch err
        err isa Test.TestSetException || rethrow()
        return err.pass, err.fail + err.error
    end
end

function suite()
    started = time_ns()
    passed, failed = test_results("Package suite") do
        cd(joinpath(ROOT, "test")) do
            Base.include(Main, joinpath(ROOT, "test", "runtests.jl"))
        end
    end
    record("metric", "julia_test_count", passed)
    record("metric", "julia_suite_seconds", (time_ns() - started) / 1.0e9)
    println("Julia ", VERSION, ", ", Threads.nthreads(), " threads, ", passed, " passing tests")
    return failed == 0
end

function aqua_impl()
    _, failed = test_results("Aqua hygiene") do
        Aqua.test_all(PadeTaylor)
    end
    record("metric", "aqua_failures", failed)
    return failed == 0
end

function aqua()
    @eval using PadeTaylor, Aqua
    return Base.invokelatest(aqua_impl)
end

function formatter_impl()
    files = julia_files(["src", "test", "lib", "benchmarks", "quality"])
    isempty(files) && error("No Julia files found. Run the gate from a complete checkout.")
    violations = 0
    for path in files
        source = read(path, String)
        if Base.invokelatest(Runic.format_string, source; filemode = true) != source
            println("Runic would reformat ", relpath(path, ROOT))
            violations += 1
        end
    end
    record("metric", "formatter_violations", violations)
    return violations == 0
end

function formatter()
    @eval using Runic
    return Base.invokelatest(formatter_impl)
end

function annotated_lines(source)
    js = JuliaSyntax
    locations = js.SourceFile(source)
    result = Set{Int}()
    for token in js.tokenize(source)
        js.kind(token) == js.Kind("Comment") || continue
        comment = js.untokenize(token, source)
        occursin(r"^# oracle: (?:(?:exact|independent|law)(?:[ \t]+.*)?|pinned[ \t]+\S.*)[ \t]*\r?$", comment) || continue
        byte = Int(first(token.range))
        line, _ = js.source_location(locations, byte)
        first_on_line = first(js.source_line_range(locations, byte))
        leading = SubString(source, first_on_line, prevind(source, byte))
        all(isspace, leading) && push!(result, line)
    end
    return result
end

function unmarked_tests!(unmarked, node, annotations, inherited = false)
    js = JuliaSyntax
    children = js.children(node)
    children === nothing && return unmarked
    if js.kind(node) == js.Kind("macrocall")
        macro_source = js.sourcetext(first(children))
        # Accept both Test.@test and @Test.test forms.
        macro_name = replace(last(split(macro_source, '.')), "@" => "")
        if startswith(lstrip(macro_source), "@") || occursin(".@", macro_source)
            if startswith(macro_name, "test")
                line, _ = js.source_location(node)
                marked = line - 1 in annotations
                if !marked && !inherited
                    push!(unmarked, line)
                end
                inherited |= marked && macro_name == "testset"
            end
        end
    end
    for child in children
        unmarked_tests!(unmarked, child, annotations, inherited)
    end
    return unmarked
end

function oracles_impl()
    count = 0
    for path in julia_files(["test"])
        source = read(path, String)
        tree = JuliaSyntax.parseall(JuliaSyntax.SyntaxNode, source; filename = path)
        for line in unmarked_tests!(Int[], tree, annotated_lines(source))
            println(relpath(path, ROOT), ":", line, " needs an oracle comment. See AGENTS.md.")
            count += 1
        end
    end
    record("metric", "tests_without_oracle", count)
    return count == 0
end

function oracles()
    @eval using JuliaSyntax
    return Base.invokelatest(oracles_impl)
end

function julia_example(block::Markdown.Code)
    if block.language == "julia" || block.language == "jldoctest"
        source = block.code
        if block.language == "jldoctest"
            prompts = [
                join(match.captures, '\n') for match in
                    eachmatch(r"(?m)^julia> (.+)((?:\n       [^\n]*)*)", source)
            ]
            source = isempty(prompts) ? first(split(source, r"(?m)^# output\s*$"; limit = 2)) : join(prompts, '\n')
        end
        parsed = Meta.parseall(source)
        return any(arg -> !(arg isa LineNumberNode), parsed.args) &&
            all(arg -> !(arg isa Expr && arg.head in (:error, :incomplete)), parsed.args)
    end
    return false
end

julia_example(block::Union{Markdown.MD, Markdown.BlockQuote, Markdown.Admonition}) =
    any(julia_example, block.content)
julia_example(block::Markdown.List) = any(item -> any(julia_example, item), block.items)
julia_example(block) = false

function undocumented_exports!(missing, mod)
    for name in names(mod)
        name == nameof(mod) && continue
        Base.isexported(mod, name) || continue
        if !isdefined(mod, name) || !Base.Docs.hasdoc(mod, name) ||
                !julia_example(Base.Docs.doc(Base.Docs.Binding(mod, name)))
            push!(missing, string(mod, ".", name))
        end
    end
    # Submodules can export names even when the parent module keeps them internal.
    for name in names(mod; all = true, imported = false)
        isdefined(mod, name) || continue
        child = getfield(mod, name)
        if child isa Module && child !== mod && parentmodule(child) === mod && nameof(child) == name
            undocumented_exports!(missing, child)
        end
    end
    return missing
end

function docstrings()
    @eval using PadeTaylor, REPL
    missing = Base.invokelatest(undocumented_exports!, String[], PadeTaylor)
    for name in missing
        println(name, " needs a docstring with a Julia example.")
    end
    record("metric", "exports_without_example", length(missing))
    return isempty(missing)
end

function prepare_environment()
    project_dir = dirname(Base.active_project())
    stamp = joinpath(project_dir, "ready")
    isfile(stamp) && return true
    Pkg.instantiate(; allow_autoprecomp = false)
    Pkg.develop(Pkg.PackageSpec(; path = ROOT); preserve = Pkg.PRESERVE_ALL)
    touch(stamp)
    return true
end

environment_ok = check(prepare_environment, MODE == "oldest" ? "Julia oldest environment" : "Julia environment")
if MODE == "oldest"
    label = "Julia oldest tests"
    if environment_ok
        check(suite, label)
    else
        record("check", label, "FAIL", 0.0)
    end
elseif MODE == "benchmarks"
    if environment_ok
        check("Benchmarks") do
            Base.include(Main, joinpath(ROOT, "benchmarks", "run.jl"))
            return true
        end
    else
        record("check", "Benchmarks", "FAIL", 0.0)
    end
else
    for (name, action) in zip(JULIA_CHECKS, (suite, aqua, formatter, oracles, docstrings))
        if !environment_ok && name in ("Julia tests", "Aqua", "Export docstrings")
            record("check", name, "FAIL", 0.0)
        else
            check(action, name)
        end
    end
end
