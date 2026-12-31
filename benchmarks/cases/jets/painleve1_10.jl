using PadeTaylor

"The jet of order 10 of `u″ = 6u² + z` in a workspace that is reused."
struct Painleve1Jet10{W}
    workspace::W
end

@inline function (kernel::Painleve1Jet10)(u)
    jet = jet!(kernel.workspace, 0.3, (u, -0.4), 0.6)
    return muladd(jet[10], 0x1p-60, 0.7)
end

work = Work(
    """
    The task is the recurrence U[k+2] = w[k] (Σ U[j] U[k-j] + z[k]/6), k = 0, …, 8,
    with one weight w[k] = 6R²/((k+1)(k+2)) known beforehand and z[k] = 0 for k ≥ 2.

    Total. The symmetric square folds to ⌊k/2⌋ + 1 products and ⌊k/2⌋ additions:
    25 products across k = 0, …, 8, of which 16 fuse with an addition. The weight is
    9 more products, 2 fused with z[0] and z[1]. So 18 multiply-adds and 9 + 7 = 16
    products.

    Chain. Along the even subsequence U[0] → U[2] → ⋯ → U[10], k = 0 costs a product
    and a multiply-add, and k = 2, 4, 6, 8 each cost a multiply-add (2U[0]U[k] added
    last) and the weight product: 5 multiply-adds and 5 products.
    """;
    chain = (fma = 5, mul = 5), total = (fma = 18, mul = 16),
)
BenchmarkCase("painleve1_jet10", Painleve1Jet10(JetWorkspace(ODE((z, u, du) -> 6u^2 + z; order = 2), Float64, 10)), work, 0.7)
