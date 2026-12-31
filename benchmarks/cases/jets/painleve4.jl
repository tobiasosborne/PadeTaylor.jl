using PadeTaylor

"The jet of order 30 of Painlevé IV in a reused workspace."
struct Painleve4Jet30{W}
    workspace::W
end

@inline function (kernel::Painleve4Jet30)(u)
    jet = jet!(kernel.workspace, 0.3, (u, -0.4), 0.25)
    return muladd(jet[30], 0x1p-60, 1.2)
end

work = Work(
    """
    The task is Painlevé IV, u″ = u′²/(2u) + (3/2)u³ + 4zu² + 2(z² - α)u + β/u
    (α = 1/2, β = -2/3), to order 30 (k = 0, …, 28).

    Total. Even after factoring both divisions by u into one quotient Q = (u′²/2 + β)/u
    and folding the constant z terms into U and U², the recurrence needs U² (196 fma +
    29 mul), U·U² (406 fma + 29 mul), (U′)² (196 fma + 29 mul), Q (406 fma + 1 div
    for 1/U[0] + 29 mul), the non-constant z terms 4R(U²)[k-1] and 2(2cR U[k-1] +
    R² U[k-2]) (28 + 55 = 83 fma), 28 derivatives U′[k] = (k+1)U[k+1]/R (28 mul), and
    29 output weights (29 mul): 1287 fma, 173 mul, 1 div.

    Chain. Because u′ appears on the right-hand side, U[k+2] depends on U[k+1] at
    every order k = 0, …, 28 (29 steps), after 1 division for 1/U[0]. Even if all
    scalar weights are folded and Q[k] is bypassed, each step takes at least 1 fma:
    1 div and 29 fma. Throughput (1287 fma) and chain (1 div + 29 fma) both yield
    about 38.5 ns on Zen 2.
    """;
    chain = (div = 1, fma = 29), total = (fma = 1287, mul = 173, div = 1),
)
BenchmarkCase(
    "painleve4_jet30",
    Painleve4Jet30(
        JetWorkspace(
            ODE((z, u, p) -> p^2 / (2u) + (3 // 2) * u^3 + 4z * u^2 + 2 * (z^2 - 1 // 2) * u - (2 // 3) / u; order = 2),
            Float64, 30
        )
    ),
    work, 1.2
)
