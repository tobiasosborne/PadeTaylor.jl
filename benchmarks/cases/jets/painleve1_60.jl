using PadeTaylor

"The jet of order 60 of `u″ = 6u² + z` in a workspace that is reused."
struct Painleve1Jet60{W}
    workspace::W
end

@inline function (kernel::Painleve1Jet60)(u)
    jet = jet!(kernel.workspace, 0.3, (u, -0.4), 0.6)
    return muladd(jet[60], 0x1p-60, 0.7)
end

work = Work(
    """
    The task is the recurrence U[k+2] = w[k] (Σ U[j] U[k-j] + z[k]/6), k = 0, …, 58,
    with one weight w[k] = 6R²/((k+1)(k+2)) known beforehand and z[k] = 0 for k ≥ 2.

    Total. The symmetric square folds to ⌊k/2⌋ + 1 products and ⌊k/2⌋ additions:
    900 products across k = 0, …, 58, of which 841 fuse with an addition. The weight
    is 59 more products, 2 fused with z[0] and z[1]. So 843 multiply-adds and
    59 + 57 = 116 products.

    Chain. Along the even subsequence U[0] → U[2] → ⋯ → U[60], k = 0 costs a product
    and a multiply-add, and k = 2, 4, …, 58 (29 steps) each cost a multiply-add
    (2U[0]U[k] added last) and the weight product: 30 multiply-adds and 30 products.
    """;
    chain = (fma = 30, mul = 30), total = (fma = 843, mul = 116),
)
BenchmarkCase("painleve1_jet60", Painleve1Jet60(JetWorkspace(ODE((z, u, du) -> 6u^2 + z; order = 2), Float64, 60)), work, 0.7)
