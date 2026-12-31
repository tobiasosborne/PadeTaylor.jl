using PadeTaylor

"The jet of order 30 of `u″ = 6u² + z` in a workspace that is reused."
struct Painleve1Jet{W}
    workspace::W
end

# The result feeds the next germ. The factor keeps that germ near 0.7. The centre
# and the scale follow it, so nothing about a germ is known before the call.
@inline function (kernel::Painleve1Jet)(u)
    jet = jet!(kernel.workspace, u - 0.4, (u, 0.3 - u), u - 0.1)
    return muladd(jet[30], 0x1p-60, 0.7)
end

work = Work(
    """
    The task is the recurrence U[k+2] = w[k] (Σ U[j] U[k-j] + z[k]/6), k = 0, …, 28,
    with one weight w[k] = 6R²/((k+1)(k+2)) that is known beforehand, and z[k] = 0 for
    k ≥ 2. This is a floor for the recurrence and not for the jet: Newton's iteration
    has a shorter chain and more operations.

    Total. The sum folds to ⌊k/2⌋ + 1 products and ⌊k/2⌋ additions: 225 products for
    all k, of which 196 fuse with an addition. The weight is one more product, fused
    with z for k = 0 and 1. So 198 multiply-adds and 29 + 27 = 56 products.

    Chain. U[k+2] needs U[k] through the product 2U[0]U[k] and the weight. In the best
    order of summation that product comes last, fused with its addition. So every
    second order costs a multiply-add and a product: 14 of each for k = 2, 4, …, 28,
    after a product and a multiply-add for k = 0. No order of summation has a
    shorter chain. Loads, stores, units and error checks are not counted.
    """;
    chain = (fma = 15, mul = 15), total = (fma = 198, mul = 56),
)
BenchmarkCase("painleve1_jet30", Painleve1Jet(JetWorkspace(ODE((z, u, du) -> 6u^2 + z; order = 2), Float64, 30)), work, 0.7)
