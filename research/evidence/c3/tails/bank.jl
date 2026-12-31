# Jets, points and true values of one set of functions, stored in a file. Two versions of the package
# are then judged on the same points.
# Usage: scripts/cap julia --project=. research/evidence/c3/tails/bank.jl SET FILE
# Sets: first15 (first review), holdout, confirm, audit, author (the author's studies), fresh (second
# review), near, unseen, final (family.jl).
using Serialization
const SET, FILE = ARGS[1], abspath(ARGS[2])
empty!(ARGS)
const HERE = joinpath(@__DIR__, "..")
const BANK = Any[]
function kernel_label(k)
    k isa PadeTaylor.TaylorKernel && return :T
    k isa PadeTaylor.PadeKernel && return :P
    k.density isa PadeTaylor.DoublePole && return :D
    return k.density.residue == 1 ? :S1 : :Sm
end
local_point(j, z) = setprecision(() -> (z - j.centre) / j.scale, 256)
function store!(T, mode, name, kernels, j, pts, size)
    return push!(BANK, (; set = SET, T = string(T), mode, name, ks = map(kernel_label, collect(kernels)), v = j.coefficients, c = j.centre, R = j.scale, pts, size))
end
# The older studies end with a call of their main function. Load them without it.
function load(file)
    path = joinpath(HERE, file)
    text = replace(read(path, String), r"setprecision\((audit|confirm|honesty|holdout|run_study), \d+\)\s*$" => "")
    include_string(Main, replace(text, "include(\"" => "include(\"" * dirname(path) * "/"), path)
    return
end

const STUDIES = Dict(
    "first15" => ("review/honesty.jl", :run_study), "holdout" => ("validation/holdout.jl", :holdout),
    "confirm" => ("validation/confirmation.jl", :confirm), "audit" => ("validation/audit.jl", :audit),
)
if haskey(STUDIES, SET)
    file, main = STUDIES[SET]
    load(file)
    # Their main functions hand every jet with its points to `assess`.
    function assess(T, mode, name, kernels, j, points)
        return store!(T, mode, name, kernels, j, [(local_point(j, z), z, Complex{BigFloat}(y)) for (_, z, y) in points], 1.0)
    end
    setprecision(() -> Base.invokelatest(getfield(Main, main)), 512)
elseif SET == "author"
    load("honesty.jl")
    problems = setprecision(() -> cases(wp_coefficients(), 30), 384)
    setprecision(256) do
        for T in (Float64, BigFloat), (name, f, c, R, oracle, density) in problems
            j = LocalJet(T.(f), T(c), T(R))
            pts = map(Iterators.product(0:23, 1:30)) do (i, l)
                z = j.centre + j.scale * (T(3) * l / 60) * cispi(T(2i + 1) / 24)
                (local_point(j, z), z, setprecision(() -> Complex{BigFloat}(oracle(reference(z))), 384))
            end
            store!(T, :clean, name, (TaylorKernel(), PadeKernel(15, 15), TauKernel(density)), j, vec(pts), 1.0)
        end
    end
else
    include("family.jl")
    functions = Dict("near" => near_cases, "unseen" => unseen_cases, "final" => final_cases, "fresh" => fresh_cases)
    setprecision(512) do
        for (i, c) in enumerate(functions[SET]()), T in (Float64, BigFloat), mode in (:clean, :rounded)
            j = local_jet(T, c, mode)
            rng = MersenneTwister(910_000 + 17i)
            pts = map(1:1000) do _
                ρ, w = T(c.depth * c.unit) * rand(rng), cispi(2 * T(rand(rng)))
                z = setprecision(() -> j.centre + j.scale * (ρ * w), 256)
                (local_point(j, z), z, Complex{BigFloat}(c.f(exact(z))))
            end
            store!(T, mode, c.name, kernels(c), j, pts, c.size)
        end
    end
end
serialize(FILE, BANK)
println(SET, " ", length(BANK), " jets")
