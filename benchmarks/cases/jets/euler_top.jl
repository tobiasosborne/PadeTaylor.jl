using PadeTaylor

"The jet of order 30 of Euler's rigid-body top (3-component system) in a reused workspace."
struct EulerTopJet30{W}
    workspace::W
end

@inline function (kernel::EulerTopJet30)(u1)
    jet = jet!(kernel.workspace, 0.0, (u1, 1.0, 0.75), 0.5)
    return muladd(jet[1][30], 0x1p-60, 0.25)
end

work = Work(
    """
    The task is the 3-component first-order system u₁′ = u₂u₃, u₂′ = -u₁u₃,
    u₃′ = -(1/3)u₁u₂ to order 30: U[c, k+1] = w[c, k] Σ U[a, j] U[b, k-j],
    k = 0, …, 29, with w[c, k] = γ[c] R / (k + 1).

    Chain. At k = 0, U[c, 1] needs 2 products. At each k = 1, …, 29 (29 steps),
    U[1, k+1] needs both U[2, k] and U[3, k] (which arrive at the same step k) plus
    the interior sum: even with w[c, k] distributed into the leading coefficients,
    combining two simultaneous products with an accumulated sum takes at least
    1 fma + 1 add (1 mul + 1 fma in parallel, then 1 add). Thus 2 mul, 29 fma and
    29 add along the chain.

    Total. Three Cauchy products of orders k = 0, …, 29 need 3 × 465 = 1395 products
    and 3 × 435 = 1305 additions, plus 3 × 30 = 90 weight products. Splitting 29 fma
    along the critical path into mul + add gives 1276 fma, 209 mul and 29 add.
    """;
    chain = (mul = 2, fma = 29, add = 29), total = (fma = 1276, mul = 209, add = 29),
)
BenchmarkCase(
    "euler_top_jet30",
    EulerTopJet30(JetWorkspace(System((z, u) -> (u[2] * u[3], -u[1] * u[3], -(1 // 3) * u[1] * u[2]), 3), Float64, 30)),
    work, 0.25
)
