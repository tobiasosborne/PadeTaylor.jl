# scripts/cap julia --project=. examples/pvi_character.jl
#
# Three checks on a generic, complex PVI germ. The SL₂ transport is in λ.
# Neither integration of the nonlinear equation in t uses that transport.
using PadeTaylor
using LinearAlgebra: det, tr

function pvi_equation(θ)
    a, b, c, d = θ
    α, β, γ, δ = (d - 1)^2 / 2, -a^2 / 2, c^2 / 2, (1 - b^2) / 2
    return ODE(; order = 2) do t, q, v
        (1/q + 1/(q-1) + 1/(q-t)) * v^2 / 2 - (1/t + 1/(t-1) + 1/(q-t)) * v +
            q * (q-1) * (q-t) / (t^2 * (t-1)^2) *
            (α + β*t/q^2 + γ*(t-1)/(q-1)^2 + δ*t*(t-1)/(q-t)^2)
    end
end

# Approach a critical point without loss from tiny values of t and q.
# On the logarithmic plane s=log(t), integrate ℓ=log(q), w=dℓ/ds.
# If q ~ A t^(1-σ), then (1-w, exp(ℓ-sw)) tends to (σ,A).
function pvi_limit(t, state, θ; depth, kwargs...)
    a, b, c, d = θ
    α, β, γ, δ = (d - 1)^2 / 2, -a^2 / 2, c^2 / 2, (1 - b^2) / 2
    eq = System(2) do s, u
        ℓ, w = u
        z, q, r = exp(s), exp(ℓ), exp(s - ℓ)
        dw = (q/(q-1) + r/(1-r)) * w^2 / 2 - (z/(z-1) + r/(1-r)) * w +
            (q-1) * (1-r) / (z-1)^2 *
            (α*q + β*r + γ*q*(z-1)/(q-1)^2 + δ*r*(z-1)/(1-r)^2)
        (w, dw)
    end
    q, v = state
    p = liftpath(eq, [log(t), -depth], (log(complex(q)), t*v/q); punctures = (0,), kwargs...)
    ℓ, w = p.state
    return (sigma = 1 - w, amplitude = exp(ℓ + depth * w))
end

function pvi_comparison(T = Float64)
    t = T(1) / 2
    θ = (complex(T(13), T(3)) / 64, T(21) / 64, T(17) / 64, T(13) / 16)
    state = (complex(T(53), T(13)) / 64, complex(T(35), -T(11)) / 64)
    options = (; order = max(40, precision(T) ÷ 2), tol = 128eps(T))
    M = pvi_monodromy(t, state, θ; options...)
    χ = pvi_character(M, θ)
    println("Pair traces (0t, t1, 01) = ", χ.pairs)
    println("max |det Mᵢ − 1| = ", maximum(abs.(det.(M) .- 1)))
    observed = tr.((M..., M[3] * M[2] * M[1]))
    println("max |tr Mᵢ − 2cos(πθᵢ)| = ", maximum(abs.(observed .- 2 .* cospi.(θ))))
    println("|Fricke cubic| = ", abs(fricke(χ)))

    eq = pvi_equation(θ)
    for a in (0, 1)
        p = liftpath(eq, lasso(t, a), state; punctures = (0, 1), options...)
        direct = pvi_character(t, p.state, θ; options...)
        predicted = pvi_braid(χ, p.sheet)
        println("After a turn around ", a, ", max |PVI − braid| = ",
            maximum(abs.(direct.pairs .- predicted.pairs)))
    end

    for (a, side) in ((0, :lower), (1, :lower), (Inf, :lower), (Inf, :upper))
        if a == 0
            initial, exponents = state, θ
        elseif a == 1
            initial = (1 - state[1], state[2])
            exponents = (θ[3], θ[2], θ[1], θ[4])
        else
            # Continue to t=2 past the specified side of 1, then
            # change variables to (1/t, q/t) at the new base point.
            via = complex(one(T), side === :lower ? -t : t)
            q, v = liftpath(eq, [t, via, 2], state; punctures = (0, 1), options...).state
            initial, exponents = (q/2, q - 2v), (θ[1], θ[3], θ[2], θ[4])
        end
        measured = pvi_limit(t, initial, exponents; depth = T(3 * precision(T)), options...)
        predicted = jimbo(χ; at = a, side)
        println("At ", a, isinf(a) ? " ($side)" : "")
        println("  nonlinear PVI  ", measured)
        println("  Jimbo          ", predicted)
        println("  |Δσ| = ", abs(measured.sigma - predicted.sigma),
            ", |ΔA| = ", abs(measured.amplitude - predicted.amplitude))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    pvi_comparison()
end
