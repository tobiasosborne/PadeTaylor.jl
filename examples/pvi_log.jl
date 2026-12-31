# scripts/cap julia --project=. examples/pvi_log.jl
#
# An inverse-logarithmic branch of PVI(1/2,0,1/2,0). Differentiating
# t(t-1)q' = q(t-q) and eliminating q' verifies the reduction to PVI.
# The Riccati equation is ( (t-1)/q )' = 1/t. We solve the full second
# order equation numerically, using the reduction only for comparison.
using PadeTaylor

function logarithmic_pvi(turns = 5)
    eq = ODE(; order = 2) do t, q, v
        (1/q + 1/(q-1) + 1/(q-t)) * v^2 / 2 - (1/t + 1/(t-1) + 1/(q-t)) * v +
            q * (q-1) * (q-t) / (2t^2 * (t-1)^2) * (1 + (t-1)/(q-1)^2)
    end
    t = 1/4
    path = lasso(t, 0; turns)
    p = liftpath(eq, path, (-3/8, 5/4); punctures = (0, 1), order = 44, tol = 2e-14)
    replay = liftpath(p.atlas, path)
    opened = pullback(inv(LogCoordinate()), p)
    println(length(p.atlas), " charts, ", length(nerve(p)), " matching edges, ",
        length(replay.walk), " charts used in replay")
    println("Start/end overlap = ", overlap_status(p.atlas, 1, length(p.atlas)))
    for k in 0:turns
        q = p.atlas(t; sheet = SheetWord(fill(1, k)))
        exact = (t - 1) / (2 + 2π * im * k)
        println("turn ", k, "   atlas = ", q, "   closed form = ", exact,
            "   |Δ| = ", abs(q - exact))
    end

    # Check values AND derivatives between the vertices, after unwrapping
    # t = exp(ζ). Each full turn translates ζ by 2πi.
    err = maximum(0:(96turns)) do j
        ζ = log(t) + 2π * im * (j / 96)
        L = 2 + ζ - log(t)
        q = (exp(ζ) - 1) / L
        dq = (exp(ζ) - q) / L
        value, derivative = derivatives(opened, ζ, Val(2))
        max(abs(value - q), abs(derivative - dq))
    end
    println("max |Δ(q,dq/dζ)| on ", 96turns + 1, " log-plane samples = ", err)
end

if abspath(PROGRAM_FILE) == @__FILE__
    logarithmic_pvi()
end
