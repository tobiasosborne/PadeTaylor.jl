# How much accuracy does the shift t ↦ t + β of a truncated series cost?
#
#     scripts/cap julia --project research/evidence/c1c2/affine.jl
#
# `affine` runs synthetic division. Its error in coefficient k is bounded by
# 2n u Σ_j C(j,k) |a_j| |β|^{j-k}. The sum divided by the exact coefficient is the
# condition number κ_k of the shift, so the bound says error ≤ 2n u κ_k. This prints
# the largest relative error, the largest κ, and their ratio in units of u.
using PadeTaylor

const n = 30
u = eps() / 2
exact(a) = Series(Rational{BigInt}.(collect(a)))
println("series                β      max rel. error   max κ      max error/(u κ)   bound 2n")
for (name, a) in (
        ("exp(t)", Series([1 / factorial(big(k)) for k in 0:n])),
        ("1/(1-t)", Series([big(1.0) for k in 0:n])),
        ("1/(1+t)", Series([big(-1.0)^k for k in 0:n])),
        ("cos(3t)", Series([iseven(k) ? big(-9.0)^(k ÷ 2) / factorial(big(k)) : big(0.0) for k in 0:n])),
    ), β in (0.1, 0.3, 0.5, 0.9)
    f = Series(Float64.(collect(a)))
    computed = affine(f, 1.0, β)
    b = Rational{BigInt}(β)
    truth = affine(exact(f), big(1) // 1, b)
    majorant = affine(Series(abs.(collect(exact(f)))), big(1) // 1, abs(b))
    errors = [Float64(abs(Rational{BigInt}(computed[k]) - truth[k])) for k in 0:n]
    relative = maximum(errors[k + 1] / Float64(abs(truth[k])) for k in 0:n)
    κ = [Float64(majorant[k] / abs(truth[k])) for k in 0:n]
    scaled = maximum(errors[k + 1] / Float64(majorant[k]) / u for k in 0:n)
    println(rpad(name, 20), rpad(β, 8), rpad(round(relative; sigdigits = 3), 17), rpad(round(maximum(κ); sigdigits = 3), 11), rpad(round(scaled; sigdigits = 3), 18), 2n)
end
