# scripts/cap julia --project=. examples/riemann_theta.jl
using PadeTaylor

# The integral columns e₁−e₂, …, e_{g−1}−e_g, e_{g−1}+e_g span all integer
# vectors with even coordinate sum. Their determinant is 2. Thus theta on
# τ = s QᵀQ at Qᵀv equals a parity projection on the full integer lattice,
# evaluated independently by two products of Jacobi triple products.
function even_sum_basis(g)
    Q = zeros(Int, g, g)
    for j in 1:(g - 1)
        Q[j, j], Q[j + 1, j] = 1, -1
    end
    Q[g - 1, g], Q[g, g] = 1, 1
    return Q
end

function jacobi_product(z, s)
    q, w = exp(big(π) * im * s), exp(2big(π) * im * z)
    return prod((1 - q^(2k)) * (1 + w * q^(2k - 1)) * (1 + q^(2k - 1) / w) for k in 1:80)
end

function compare_theta(g, s)
    Q = even_sum_basis(g)
    v = [(j + (j - 5) * im) / big(43) for j in 1:g]
    z, τ = transpose(Q) * v, s * (transpose(Q) * Q)
    calc = riemann_theta(z, τ; tol = BigFloat("1e-106"), report = true)
    ref = sum(prod(jacobi_product(x + shift, s) for x in v) for shift in (0, 1 // 2)) / 2
    err = abs(calc.value - ref)
    println("g = ", g, ", ", calc.terms, " lattice points")
    println("  θ          ", calc.value)
    println("  parity     ", ref)
    println("  |error|    ", Float64(err), ", truncation bound ", Float64(calc.tail))
    @assert err < BigFloat("1e-100")
end

setprecision(BigFloat, 416) do
    compare_theta(3, (1 + 4im) / big(5))
    compare_theta(10, (1 + 24im) / big(3))
end
