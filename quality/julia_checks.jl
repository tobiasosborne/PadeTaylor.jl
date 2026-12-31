# The suite is included into `Main`. The checks live in their own module so that a
# test helper named `check` or `record` cannot replace them.
module GateChecks

using Pkg
using Test
using Markdown
using TOML

const ROOT, MODE, REPORT, CHANNEL = ARGS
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

count_broken(result) = 0
count_broken(::Test.Broken) = 1
count_broken(set::Test.DefaultTestSet) = sum(count_broken, set.results; init = 0)

function test_directories()
    libraries = sort(readdir(joinpath(ROOT, "lib"); join = true))
    return [joinpath(ROOT, "test"); filter(isdir, joinpath.(libraries, "test"))]
end

"Run tests and return the numbers of passed, failed and broken assertions."
function test_results(run, title)
    try
        report = @testset "$title" begin
            run()
        end
        counts = Test.get_test_counts(report)
        if counts isa Tuple # Julia 1.10
            return counts[1] + counts[5], 0, count_broken(report)
        end
        return counts.passes + counts.cumulative_passes, 0, count_broken(report)
    catch err
        err isa Test.TestSetException || rethrow()
        return err.pass, err.fail + err.error, err.broken
    end
end

function suite()
    started = time_ns()
    passed, failed, broken = test_results("Package suite") do
        for directory in test_directories()
            # A `module` expression, unlike `Module()`, defines the `include` a suite needs.
            library = gensym(:LibraryTests)
            sandbox = directory == joinpath(ROOT, "test") ? Main : Core.eval(Main, :(module $library end))
            @testset "$directory" begin
                cd(directory) do
                    Base.include(sandbox, joinpath(directory, "runtests.jl"))
                end
            end
        end
    end
    record("metric", "julia_test_count", passed)
    record("metric", "julia_tests_broken", broken)
    record("metric", "julia_suite_seconds", (time_ns() - started) / 1.0e9)
    println("Julia ", VERSION, ", ", Threads.nthreads(), " threads, ", passed, " passing tests, ", broken, " broken")
    println("Julia bounds option ", Base.JLOptions().check_bounds)
    return failed == 0 && broken == 0
end

function aqua_impl()
    _, failed, _ = test_results("Aqua hygiene") do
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
    # Everything the project owns. `archive/` and `research/` are kept as they were.
    owned = filter(readdir(ROOT)) do name
        isdir(joinpath(ROOT, name)) && !startswith(name, '.') && name ∉ ("archive", "research")
    end
    files = julia_files(owned)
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

"The called name of a macro call, `test` for `@test`, `Test.@test` and `@Test.test`."
function macro_name(node)
    source = JuliaSyntax.sourcetext(first(JuliaSyntax.children(node)))
    # JuliaSyntax omits the @ from the source range of an unqualified macro name.
    return replace(last(split(strip(source), '.')), "@" => "")
end

"Whether the call is `@test true`, which no bug can turn red."
function tautology(node)
    js = JuliaSyntax
    arguments = js.children(node)[2:end]
    return macro_name(node) == "test" && !isempty(arguments) &&
        js.kind(first(arguments)) == js.Kind("Bool") && js.sourcetext(first(arguments)) == "true"
end

function unmarked_tests!(unmarked, node, annotations, inherited = false)
    js = JuliaSyntax
    children = js.children(node)
    children === nothing && return unmarked
    if js.kind(node) == js.Kind("macrocall") && startswith(macro_name(node), "test")
        line, _ = js.source_location(node)
        marked = line - 1 in annotations
        if !(marked || inherited) || tautology(node)
            push!(unmarked, line)
        end
        inherited |= marked && macro_name(node) == "testset"
    end
    for child in children
        unmarked_tests!(unmarked, child, annotations, inherited)
    end
    return unmarked
end

"Collect the string literals in the arguments of a call, in order."
function literals!(parts, node)
    js = JuliaSyntax
    if js.kind(node) == js.Kind("String")
        push!(parts, node.val)
    elseif js.children(node) !== nothing
        foreach(child -> literals!(parts, child), js.children(node))
    end
    return parts
end

"Paths named literally by `include(\"a.jl\")` or `include(joinpath(@__DIR__, \"a.jl\"))`."
function included_files!(found, node, directory)
    js = JuliaSyntax
    children = js.children(node)
    children === nothing && return found
    if js.kind(node) == js.Kind("call") && last(split(js.sourcetext(first(children)), '.')) == "include"
        parts = foldl(literals!, children[2:end]; init = String[])
        isempty(parts) || push!(found, normpath(joinpath(directory, parts...)))
    end
    foreach(child -> included_files!(found, child, directory), children)
    return found
end

macro_reference(node) = false
macro_reference(node::Symbol) = startswith(String(node), "@test")
macro_reference(node::QuoteNode) = macro_reference(node.value)
macro_reference(node::Expr) = node.head == :. && any(macro_reference, node.args)

# An alias can hide the invocation from syntax inspection. Keep direct Test
# macro calls, including qualified calls, so coverage is visible in the tree.
function test_aliases(node)
    node isa Expr || return 0
    creates_alias = node.head in (:(=), :as) && length(node.args) == 2 &&
        macro_reference(node.head == :as ? first(node.args) : last(node.args))
    return Int(creates_alias) + sum(test_aliases, node.args; init = 0)
end

function oracles_impl()
    count = 0
    includes = Dict{String, Vector{String}}()
    directories = test_directories()
    for path in julia_files(directories)
        source = read(path, String)
        tree = JuliaSyntax.parseall(JuliaSyntax.SyntaxNode, source; filename = path)
        aliases = test_aliases(Meta.parseall(source))
        if aliases > 0
            println(relpath(path, ROOT), " aliases Test macros. Use direct test macro calls.")
            count += aliases
        end
        includes[path] = included_files!(String[], tree, dirname(path))
        for line in unmarked_tests!(Int[], tree, annotated_lines(source))
            println(relpath(path, ROOT), ":", line, " needs an oracle comment and a falsifiable test. See AGENTS.md.")
            count += 1
        end
    end
    record("metric", "tests_without_oracle", count)
    pending = joinpath.(directories, "runtests.jl")
    reached = Set{String}()
    while !isempty(pending)
        path = pop!(pending)
        path in reached && continue
        push!(reached, path)
        append!(pending, get(includes, path, String[]))
    end
    unreached = setdiff(keys(includes), reached)
    for path in unreached
        println(relpath(path, ROOT), " is never run. Include it by a literal path, starting from test/runtests.jl.")
    end
    record("metric", "unreached_test_files", length(unreached))
    return count == 0 && isempty(unreached)
end

function oracles()
    @eval using JuliaSyntax
    return Base.invokelatest(oracles_impl)
end

examples!(found, block) = found
examples!(found, block::Union{Markdown.MD, Markdown.BlockQuote, Markdown.Admonition}) =
    foldl(examples!, block.content; init = found)
examples!(found, block::Markdown.List) =
    foldl((found, item) -> foldl(examples!, item; init = found), block.items; init = found)
function examples!(found, block::Markdown.Code)
    # The language may carry Documenter options, as in "jldoctest; output = false".
    first(split(block.language, r"[ ;]"; limit = 2)) in ("julia", "jldoctest") && push!(found, block.code)
    return found
end

"Evaluate `code` in `sandbox` and return what a REPL would print."
function repl_output(sandbox, code)
    return mktemp() do path, io
        value = try
            redirect_stdout(() -> include_string(sandbox, code, "docstring example"), io)
        catch err
            err isa LoadError && (err = err.error)
            print(io, "ERROR: ")
            Base.invokelatest(showerror, io, err)
            nothing
        end
        if value !== nothing && !endswith(rstrip(code), ';')
            context = IOContext(io, :limit => true, :module => sandbox)
            Base.invokelatest(show, context, MIME"text/plain"(), value)
        end
        flush(io)
        read(path, String)
    end
end

tidy(text) = strip(replace(text, r"[ \t]+$"m => ""))

"""
Run one docstring example in `sandbox`. A block with `julia>` prompts, or with a
`# output` line, has to print exactly the output it shows. Any other block has to
run without an error. Return a description of the failure, or `nothing`.
"""
function example_failure(sandbox, source)
    prompts = collect(eachmatch(r"^julia> (.*(?:\n {7}.*)*)\n?((?:(?!julia> ).*\n?)*)"m, source))
    if !isempty(prompts)
        steps = [(replace(m[1], "\n       " => "\n"), m[2]) for m in prompts]
    elseif occursin(r"^# output\s*$"m, source)
        steps = [Tuple(split(source, r"^# output\s*$"m; limit = 2))]
    else
        isempty(strip(source)) && return "the example is empty"
        try
            include_string(sandbox, source, "docstring example")
            return nothing
        catch err
            return sprint(showerror, err)
        end
    end
    for (code, expected) in steps
        actual = tidy(repl_output(sandbox, String(code)))
        actual == tidy(expected) || return "`$(strip(code))` printed\n$actual\ninstead of\n$(tidy(expected))"
    end
    return nothing
end

"Say why the export has no passing example, or return `nothing`."
function example_problem(mod, name)
    isdefined(mod, name) && Base.Docs.hasdoc(mod, name) || return "needs a docstring with a Julia example."
    # Parse the raw text: `doc` relabels a leading signature block as a Julia example.
    texts = [join(doc.text) for doc in Base.Docs.doc(Base.Docs.Binding(mod, name)).meta[:results]]
    found = foldl(examples!, Markdown.parse.(texts); init = String[])
    isempty(found) && return "needs a docstring with a Julia example."
    sandbox = Module(:DocstringExample)
    Core.eval(sandbox, :(using PadeTaylor))
    for source in found
        failure = Base.invokelatest(example_failure, sandbox, source)
        failure === nothing || return "has a wrong docstring example: $failure"
    end
    return nothing
end

function undocumented_exports!(missing, mod)
    for name in names(mod)
        name == nameof(mod) && continue
        Base.ispublic(mod, name) || continue
        problem = example_problem(mod, name)
        problem === nothing || push!(missing, string(mod, ".", name, " ", problem))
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
    foreach(println, missing)
    record("metric", "exports_without_example", length(missing))
    return isempty(missing)
end

function prepare_environment()
    string(VERSION) == CHANNEL || error("Expected Julia $CHANNEL, but Julia $VERSION is running.")
    project_dir = dirname(Base.active_project())
    stamp = joinpath(project_dir, "ready")
    isfile(stamp) && return true
    Pkg.instantiate(; allow_autoprecomp = false)
    Pkg.develop(Pkg.PackageSpec(; path = ROOT); preserve = Pkg.PRESERVE_ALL)
    touch(stamp)
    return true
end

environment_label = MODE == "oldest" ? "Julia oldest environment" :
    MODE == "default-bounds" ? "Julia default-bounds environment" : "Julia environment"
environment_ok = check(prepare_environment, environment_label)
if MODE in ("oldest", "default-bounds")
    label = MODE == "oldest" ? "Julia oldest tests" : "Julia default-bounds tests"
    if environment_ok
        check(suite, label)
    else
        record("check", label, "FAIL", 0.0)
    end
elseif MODE == "benchmarks"
    if environment_ok
        check("Benchmarks") do
            Base.include(@__MODULE__, joinpath(ROOT, "benchmarks", "run.jl"))
            metrics = TOML.parsefile(joinpath(ROOT, "quality", "ratchet.toml"))["metrics"]
            run = Base.invokelatest(() -> getfield(getfield(@__MODULE__, :Benchmarks), :run_benchmarks))
            return Base.invokelatest(run, joinpath(ROOT, "benchmarks", "cases"), metrics, record)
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

end
