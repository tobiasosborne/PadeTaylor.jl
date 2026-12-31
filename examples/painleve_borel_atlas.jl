# scripts/cap julia --project=. examples/painleve_borel_atlas.jl
# An atlas on the Borel plane of the formal series of Painlevé I, u″ = 6(u² − z), u ∼ √z. With x = (8√3/5) z^(5/4),
# u/√z = 1 − 4/(25x²) + Σ e[k]/(25^k x^(2k)). The atlas fits the singularity and the Stokes multiplier from the
# coefficients alone. The references are the closed forms of Garoufalidis, Its, Kapaev and Mariño.
using PadeTaylor
include("oracles/painleve_borel.jl")

# The recurrence of the integers e[k], from the Boutroux form of the equation.
function formal_series(n)
    e = zeros(BigInt, n)
    e[2] = -392
    for k in 3:n
        v = 100(k - 1)^2 * e[k-1]
        for j in 2:k-2
            v -= div(e[j] * e[k-j], 2)
        end
        e[k] = v
    end
    c = [BigFloat(e[k]) / big(25)^k for k in 1:n]
    c[1] = -big(4) / 25
    return c
end

setprecision(1024) do
    for n in (120, 240)
        B = borel_atlas(formal_series(n); tol = big"1e-25")
        data = B.problem
        S = stokes_constant(B) / sqrt(PainleveBorelOracle.action())
        ref = PainleveBorelOracle.stokes()
        println(n, " terms, ", length(B), " charts, ", length(nerve(B)), " edges")
        println("  |action − 1|             = ", Float64(abs(data.action - 1)), "   estimated ", Float64(data.action_error))
        println("  |exponent + 1/2|         = ", Float64(abs(data.exponent + 1//2)))
        println("  Stokes, relative error   = ", Float64(abs(S / ref - 1)),
                "   estimated ", Float64(data.stokes_error / abs(stokes_constant(B))))
        r = borel_monodromy(borel_atlas(formal_series(n); tol = big"1e-12"), lasso(big"0.9", big"1.0"; turns = 2, n = 24))
        println("  two turns about +1: sheets ", unique(r.sheets), ", |B(end) − B(start)| = ",
                Float64(abs(last(r.values) - first(r.values))))
    end
end
