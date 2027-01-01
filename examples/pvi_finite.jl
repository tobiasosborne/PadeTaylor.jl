# Target R2: every algebraic solution of Painlevé VI whose linear equation has the binary tetrahedral, octahedral or icosahedral group as its
# monodromy group. `pvi_finite` enumerates them from the multiplication table of the group: 4, 11 and 42 up to Okamoto's transformations.
#
#     PT_CAP_THREADS=32 scripts/cap julia --gcthreads=8 --project=lib/Painleve examples/pvi_finite.jl [group] [numbers]
#
# The character of one branch gives its expansion at 0 or 1 by Jimbo's formula, and all else is continuation. Two checks:
# - The branches found, and how turns about 0 and 1 permute them, against the orbit of the character, which is arithmetic in the group.
# - The linear equation is solved around its singularities in ball arithmetic, from a germ on the last branch found. Its traces have to be those of
#   the member of the orbit that belongs to this branch. This uses neither Jimbo's formula nor the atlas beyond that germ.
using PadeTaylor, Painleve, Printf
import Nemo

function check(group, n, o)
    t = @elapsed S = pvi_algebraic(o)
    # The atlas starts at some member of the orbit, and numbers the branches from there. A symmetric orbit looks the same from several members.
    starts = filter!(r -> r.loops == S.loops, [pvi_orbit(o.theta, p) for p in o.pairs])
    b = branching(S)
    same = !isempty(starts)
    a = S.surface.sheets[last(S.branches)]
    τ = complex(0.05, 1.05)
    g = germ_at(a, τ)
    z, v = position(Modular(), big(τ)), speed_at(Modular(), big(τ))
    u = big.(complex.(real.(g.state), imag.(g.state)))
    θ = o.theta
    e = PVI((θ[4] - 1)^2 // 2, -θ[1]^2 // 2, θ[3]^2 // 2, (1 - θ[2]^2) // 2)
    found = monodromy_data(e, z, (u[1], u[2] / v); theta = θ).pairs
    middle = complex.(BigFloat.(Nemo.midpoint.(real.(found))), BigFloat.(Nemo.midpoint.(imag.(found))))
    d = minimum(r -> Float64(maximum(abs.(middle .- last(r.pairs)))), starts; init = Inf)
    @printf("%-12s %2d  θ = (%s)  %2d branches, genus %d, about 0 %s, %5d charts in %4.1f s; permutations as in the group: %s; traces on the last branch off by %.0e\n",
        group, n, join(map(x -> string(numerator(x), "/", denominator(x)), o.theta), ", "), length(S), b.genus,
        join(b.zero, "+"), sum(length, values(S.surface.sheets)), t, same, d)
    flush(stdout)
    return same && d < 1e-15
end

function main(groups = (:tetrahedral, :octahedral, :icosahedral), numbers = nothing)
    setprecision(BigFloat, 256) do
        ok = Bool[]
        for group in groups
            list = pvi_finite(group)
            for n in something(numbers, eachindex(list))
                push!(ok, check(group, n, list[n]))
            end
        end
        println(count(ok), " of ", length(ok), " as they should be")
        all(ok) || error("Some solutions are not those of their group.")
    end
end
abspath(PROGRAM_FILE) == @__FILE__() && main((isempty(ARGS) ? () : ((Symbol(ARGS[1]),),))..., (length(ARGS) > 1 ? (parse.(Int, ARGS[2:end]),) : ())...)
