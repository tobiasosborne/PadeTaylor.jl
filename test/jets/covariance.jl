# The equation in other units: `v(ζ) = u(ζ / λ) / A` has the jets of `u`, divided by `A`.
module JetCovariance

# Glue code runs once, so it is interpreted and not compiled.
Base.Experimental.@compiler_options compile = min optimize = 0 infer = false

using PadeTaylor, Test
using ..Equations

powers(λ, A, c, state) = c.shape == Val(0) ? map(v -> v / A, state) : ntuple(j -> state[j] / (A * λ^(j - 1)), length(state))
scaled_coefficients(state, R) = ntuple(j -> state[j] * R^(j - 1) / factorial(j - 1), length(state))

"""
Whether powers of two change no bit, for lengths and amplitudes near 1e±150.

No factor is one. The tracer would then share nodes, and every pattern of
sharing is a tape of its own that has to be compiled.
"""
function binary_covariance(c, start)
    jet_in_units(i, j) = jet(
        stretched(c, big(2 // 1)^i, big(2 // 1)^j), ldexp(Float64(c.centre), i),
        TaylorState(map(x -> ldexp(x, -j), start)), ldexp(0.25, i), 60
    )
    u = jet_in_units(3, -5)
    return map(((498, 7), (-498, 7), (7, 498), (7, -498), (498, 498), (-498, 498), (-9, 11))) do (i, j)
        v = jet_in_units(i, j)
        all(a[k] === ldexp(b[k], -5 - j) for (a, b) in zip(rows(v), rows(u)) for k in 0:60)
    end
end

"The errors at lengths 1e150 and 1e-150, which are not powers of two, against the equation as it is."
function decimal_covariance(c, start)
    A = big(2) // 1
    return map((big(10 // 1)^150, big(10 // 1)^-150)) do λ
        ζ = Float64(c.centre * λ)
        reference = jet(problem(c), big(ζ) / λ, TaylorState(map(big, start)), big(Float64(λ / 4)) / λ, 60)
        v = jet(stretched(c, λ, A), ζ, TaylorState(map(x -> x / 2, start)), Float64(λ / 4), 60)
        spread(map(x -> 2x, rows(v)), rows(reference))
    end
end

function exact_covariance(c)
    λ, A = big(-7) // 3, big(5) // 11
    u = jet(plain(c), c.centre, c.state, 1 // 2, 12)
    v = jet(stretched(c, λ, A), λ * c.centre, powers(λ, A, c, c.state), λ / 2, 12)
    return all(A * a == b for (a, b) in zip(rows(v), rows(u)))
end

results = side_by_side(cases) do c
    state = map(Float64, Tuple(c.state))
    start = c.shape == Val(0) ? state : scaled_coefficients(state, 0.25)
    (binary = binary_covariance(c, start), decimal = decimal_covariance(c, start))
end
# oracle: law `Tape.inVariable_covariant`, `Tape.jet_inUnits`
@testset "Scale covariance: $(c.name)" for (c, result) in zip(cases, results)
    @test all(result.binary)
    @test maximum(result.decimal) <= 8
end

# oracle: law `Tape.inVariable_covariant`, exactly, for factors that are not powers of two
@testset "Exact covariance: $(c.name)" for (c, result) in zip(exact_cases, side_by_side(exact_covariance, exact_cases))
    @test result
end

end
