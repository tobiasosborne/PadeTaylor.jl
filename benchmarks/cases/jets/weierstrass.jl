using PadeTaylor

"The jet of order 30 of the Weierstrass equation `u″ = 6u²` in a reused workspace."
struct WeierstrassJet30{W}
    workspace::W
end

@inline function (kernel::WeierstrassJet30)(u)
    jet = jet!(kernel.workspace, 0.0, (u, -0.4), 0.6)
    return muladd(jet[30], 0x1p-60, 0.7)
end

work = Work(
    """
    The task is the recurrence U[k+2] = w[k] Σ U[j] U[k-j], k = 0, …, 28, with one
    precomputed weight w[k] = 6R²/((k+1)(k+2)).

    Total. The symmetric square folds to ⌊k/2⌋ + 1 products and ⌊k/2⌋ additions:
    225 products across k = 0, …, 28, of which 196 fuse with an addition. Multiplying
    by w[k] adds 29 products, none fusing with a forcing term. So 196 multiply-adds
    and 29 + 29 = 58 products.

    Chain. At k = 0, U[2] = w[0] U[0]² costs 2 products. For k = 2, 4, …, 28 (14
    steps), U[k+2] needs U[k] through 2U[0]U[k] fused with the remaining sum and the
    weight product: 14 multiply-adds and 16 products in total.
    """;
    chain = (fma = 14, mul = 16), total = (fma = 196, mul = 58),
)
BenchmarkCase("weierstrass_jet30", WeierstrassJet30(JetWorkspace(ODE((z, u, du) -> 6u^2; order = 2), Float64, 30)), work, 0.7)
