# scripts/cap julia --project=. examples/pii_airy_tail.jl
include("../lib/Painleve/src/airy_tail.jl")
include("oracles/airy_fredholm.jl")

setprecision(256) do
    println("Painlevé II   q ~ k Ai,   relative error in (q, q′) against Airy determinants")
    for k in (big"0.75", big"1.0", sqrt(big"2.0"), big"8.0")
        for x in (6, nothing)
            g = pii_airy_tail(k; rtol = big"1e-60", x)
            f = airy_fredholm(g.z; kappa = k)
            measured = maximum(abs.(g.state ./ (f.q, f.dq) .- 1))
            println("k = ", Float64(k), "   x = ", Float64(g.z),
                    "   measured = ", Float64(measured), "   estimated ≤ ", Float64(g.relative_error))
            @assert measured <= g.relative_error
        end
    end
end
