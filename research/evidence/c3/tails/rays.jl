# The march along a ray against a dense sweep of the pointwise estimate, on random functions with one
# to five poles. "random": tolerances 1e-14 to 1e-5. "humps": the tolerance lies just below a local maximum
# of the estimate along the ray, which the march must not step over.
# Usage: scripts/cap julia --project=. research/evidence/c3/tails/rays.jl [SEED]
using PadeTaylor, Random
function rays(rng, humps; functions = 3000)
    n, unsound, missed, rejected = 0, 0, 0, 0
    for _ in 1:functions
        l = rand(rng, 1:2)
        P = [(0.5 + 1.2rand(rng)) * cispi(2rand(rng)) for _ in 1:rand(rng, 1:5)]
        f = ComplexF64[sum((l == 2 ? k + 1 : -1) * p^-(k + l) for p in P) for k in 0:30]
        kernel = rand(rng) < 0.6 ? TauKernel(l == 2 ? DoublePole() : SimplePole(1)) : PadeKernel(15, 15)
        e = errorprofile(build(kernel, f))
        isfinite(e.tail) || (rejected += 1; continue)
        for _ in 1:4
            w = cispi(2rand(rng))
            tol = exp10(-14 + 9rand(rng))
            if humps
                E = [e(x * w) for x in 0.3:0.005:1.6]
                top = [i for i in 2:(length(E) - 1) if E[i - 1] < E[i] > E[i + 1]]
                isempty(top) && continue
                tol = E[rand(rng, top)] * (1 - exp10(-1 - 2rand(rng)))
            end
            e(0.0) <= tol || continue
            r = radius_at(e, tol, w)
            isfinite(r) || continue
            n += 1
            D = read_domain(e, tol)
            S = range(0, 1.4r, 3000)
            i = findfirst(x -> !(e(x * w) <= tol), S)
            unsound += i !== nothing && r > S[i] * (1 + 1.0e-9)
            # The sweep can miss a spike which the march has found.
            missed += (i === nothing || S[i] - r > 2step(S)) && all(x -> e(x * r * w) <= tol, range(1, 1.001, 2001))
            unsound += count(x -> x * r * w in D, (1 + 1.0e-6, 1.02, 1.1, 1.4))
            missed += count(x -> !(x * r * w in D), (rand(rng), 0.999, 1 - 1.0e-9))
        end
    end
    return println(humps ? "humps" : "random", ": rays ", n, ", beyond an exit ", unsound, ", missed ", missed, ", functions without a bound ", rejected)
end
seed = isempty(ARGS) ? 1 : parse(Int, ARGS[1])
rays(MersenneTwister(seed), false)
rays(MersenneTwister(seed), true)
