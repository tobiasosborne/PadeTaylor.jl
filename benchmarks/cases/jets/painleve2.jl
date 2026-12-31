using PadeTaylor

"The jet of order 30 of Painlevé II `u″ = 2u³ + zu + 1/2` in a reused workspace."
struct Painleve2Jet30{W}
    workspace::W
end

@inline function (kernel::Painleve2Jet30)(u)
    jet = jet!(kernel.workspace, 0.3, (u, -0.4), 0.5)
    return muladd(jet[30], 0x1p-60, 0.7)
end

work = Work(
    """
    The task is U[k+2] = w[k] ((U³)[k] + (zU)[k]/2 + α/2 δ[k,0]), k = 0, …, 28,
    with w[k] = 2R²/((k+1)(k+2)) and α = 1/2.

    Total. Computing V = U² (symmetric, 225 products: 196 fma + 29 mul) and W = U·V
    (435 products: 406 fma + 29 mul) needs fewer operations than Miller's recurrence
    and no division. Folding c/2 into V[0] (1 add) leaves R/2 · U[k-1] for k = 1..28
    (28 fma), and the 29 weights w[k] fuse once with α/2 at k = 0 (1 fma + 28 mul):
    631 multiply-adds, 86 products and 1 addition.

    Chain. At k = 0, U[2] = w[0](U[0](U[0]² + c/2) + α/2) takes at least 2 multiply-
    adds (with w[0]U[0] in parallel). Even substituting V[k] into W[k] to collapse
    (3U[0]² + c/2)U[k] into one multiply-add leaves 1 fma and 1 weight product per
    even step k = 2, 4, …, 28: 16 multiply-adds and 14 products.
    """;
    chain = (fma = 16, mul = 14), total = (fma = 631, mul = 86, add = 1),
)
BenchmarkCase("painleve2_jet30", Painleve2Jet30(JetWorkspace(ODE((z, u, du) -> 2u^3 + z * u + 1 // 2; order = 2), Float64, 30)), work, 0.7)
