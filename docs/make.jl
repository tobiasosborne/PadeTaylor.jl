# The documentation as a website, in docs/build/index.html. The examples in its pages run while it is made, and an example that fails stops it.
#
#     julia --project=docs -e 'using Pkg; Pkg.instantiate()'
#     julia --project=docs docs/make.jl
#
# docs/publish puts it on the gh-pages branch, beside the viewer: https://tobiasosborne.github.io/PadeTaylor.jl/docs/

using Documenter, PadeTaylor, Painleve

const SRC = joinpath(@__DIR__, "src")
const ROOT = dirname(@__DIR__)

# The tables and the faces and colours have their own places in the repository.
tables = joinpath(SRC, "tables")
rm(tables; recursive = true, force = true)
mkpath(tables)
foreach(f -> cp(joinpath(@__DIR__, "tables", f), joinpath(tables, f == "README.md" ? "index.md" : f)), readdir(joinpath(@__DIR__, "tables")))
faces = joinpath(SRC, "assets", "design")
rm(faces; recursive = true, force = true)
mkpath(faces)
foreach(f -> cp(joinpath(ROOT, "design", "package", f), joinpath(faces, f)), ("tokens.css", "fonts"))

# The reference has one page for each group of files. A file in none of the groups goes to the last one.
sources(M) = sort([relpath(joinpath(d, f), pkgdir(M, "src")) for (d, _, fs) in walkdir(pkgdir(M, "src")) for f in fs if endswith(f, ".jl")])
function reference(M, dir, groups)
    left, pages = sources(M), Pair{String, String}[]
    mkpath(joinpath(SRC, dir))
    for (title, prefixes) in groups
        mine = filter(f -> any(p -> startswith(f, p), prefixes), left)
        setdiff!(left, mine)
        file = joinpath(dir, replace(lowercase(title), r"[^a-z]+" => "-") * ".md")
        open(joinpath(SRC, file), "w") do io
            println(io, "# ", title, "\n\n```@autodocs\nModules = [", nameof(M), "]\nPrivate = false\nPages = ", "src/" .* mine, "\n```")
        end
        push!(pages, title => file)
    end
    return pages
end
names_of = reference(Painleve, "reference/painleve", [
    "Transcendents" => ["transcendent", "realline", "store", "airy_tail", "catalogue"],
    "Painlevé equations" => ["equations", "modular", "surface", "pvi.jl"],
    "Solutions by a condition" => ["hastings", "named", "tronquee", "airy_edge"],
    "Solutions in closed form" => ["rational", "classical", "closed", "pvi_finite"],
    "Tau functions and Tracy–Widom" => ["tau", "tracy_widom"],
    "Bäcklund transformations" => ["backlund"],
    "Connection problems" => [""]])
engine = reference(PadeTaylor, "reference/padetaylor", [
    "Problems and jets" => ["problems", "jets", "series"],
    "Approximants" => ["approximants"],
    "Domains and covers" => ["geometry"],
    "Charts, atlases and growth" => ["charts", "atlas", "growth", "errors"],
    "Makers" => ["makers"],
    "Surfaces and curves" => ["surfaces", "curves"],
    "Validated arithmetic" => [""]])

title(f) = replace(first(eachline(joinpath(tables, f))), r"^#+ *" => "")
makedocs(;
    sitename = "PadeTaylor.jl",
    modules = [PadeTaylor, Painleve],
    format = Documenter.HTML(; assets = ["assets/site.css"], prettyurls = false, edit_link = nothing, repolink = nothing, inventory_version = "dev",
        size_threshold = nothing, example_size_threshold = nothing),
    remotes = nothing,
    pages = [
        "A name and a number" => "index.md",
        "Solutions" => "solutions.md",
        "Poles, zeros, infinity" => "plane.md",
        "Any equation" => "atlas.md",
        "Tables" => ["tables/index.md"; [title(f) => joinpath("tables", f) for f in readdir(tables) if endswith(f, ".md") && f != "index.md"]],
        "Reference: Painleve" => names_of,
        "Reference: PadeTaylor" => engine],
    # Some docstrings name things that are not exported, and the examples in a few are fragments.
    warnonly = [:cross_references, :missing_docs, :docs_block],
    doctest = false)
