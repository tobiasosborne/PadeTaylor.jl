# DESIGN §3 on a stored set, and the soundness of the read domain at 1e-10.
# After a minute per row it stops checking reads, which happens with the older package only.
# Usage: scripts/cap julia --project=PACKAGE research/evidence/c3/tails/study.jl FILE
# A row passes if at least 99 % of the points satisfy X ≤ 10E and median(E) ≤ 100 median(X).
# "false" counts points of read_domain(1e-10) whose error exceeds 1e-9 (times the amplitude of the function).
using PadeTaylor, Serialization
quantile_sample(x, p) = sort(x)[ceil(Int, p * length(x))]
fmt(x) = string(round(Float64(x); sigdigits = 3))
kernel(s) = s === :T ? TaylorKernel() : s === :P ? PadeKernel(15, 15) : TauKernel(s === :D ? DoublePole() : SimplePole(s === :S1 ? 1 : -1))

function row(b, s)
    j = LocalJet(b.v, b.c, b.R)
    id = "$(b.set) $(b.T) $(b.mode) $(b.name) $(s in (:T, :P) ? s : :τ)"
    a = build(kernel(s), j)
    e = errorprofile(a)
    tol = 1.0e-10 * b.size
    X, E = Float64[], Float64[]
    inside, wrong, reach = 0, 0, 0.0
    domain = !(e(zero(real(eltype(b.v)))) <= tol) || !isfinite(e.tail) ? nothing : read_domain(e, tol)
    largest = maximum(p -> abs(p[1]), b.pts)
    # The older package needs seconds per point along a cut at 256 bits.
    stop = time() + 60
    for (t, z, y) in b.pts
        v = a.suspect ? first(PadeTaylor._localjet(a, a.kernel, t, Val(1))) : a(z)
        x = Float64(abs(v - y))
        push!(X, x)
        push!(E, Float64(e(t)))
        if domain !== nothing && time() < stop && t in domain
            inside += 1
            reach = max(reach, 1.5Float64(abs(t) / largest))
            wrong += x > 10tol
        end
    end
    covered = count(X .<= 10 .* E) / length(X)
    m = quantile_sample(X, 0.5)
    ratio = iszero(m) ? 1.0 : quantile_sample(E, 0.5) / m
    verdict = a.suspect ? "reject" : covered >= 0.99 && ratio <= 100 ? "pass" : covered < 0.99 ? "UNDER" : "OVER"
    println(join((id, fmt(100covered), fmt(ratio), verdict, "false", wrong, "of", inside, "reach", fmt(reach)), " "))
    return
end
println("set field jet function kernel %covered median(E)/median(X) verdict | false reads | depth reached, 1.5 is all")
setprecision(BigFloat, 256) do
    for b in deserialize(ARGS[1]), s in b.ks
        row(b, s)
    end
end
