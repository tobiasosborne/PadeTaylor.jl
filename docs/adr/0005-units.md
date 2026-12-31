# ADR 0005 · Every series on the tape is held at size one

Accepted 2026-12-31.

Near a pole at distance 1e-150, `u″ = 6u²` has `u ≈ 1e300`. The jet in the scaled
variable fits a `Float64`, but `u²` does not. So row `i` of the workspace is
stored divided by a power of two `2^{e_i}`, chosen from order 0, and the powers
move into the weights of the linear operations. Lean: `Jets.Tape.jet_inUnits`.

Multiplying by a power of two is exact. Hence the jet of an equation in other
units of length and amplitude has the same mantissas to the last bit when the
factors are powers of two (`Jets.Tape.inVariable_covariant`), and the tests ask
for equality of bits at lengths and amplitudes 2^±498, order 60, on every
equation of the suite.

Derivatives `u⁽ʲ⁾` of a germ may leave the range where `R^j u⁽ʲ⁾/j!` does not.
`TaylorState` passes the latter.

The unit of a component is raised when the right-hand side shows that its later
coefficients are larger by more than a 64th of the exponent range. An error in
the unit is multiplied by the degree of the equation. With an eighth of the
range, `u′ = 1 + u¹²` at `u = 1e-30` threw `JetOverflow` for a jet of size one.

A coefficient of the result that is not representable throws `JetOverflow`.
`BigFloat` and exact types have no units, because their range suffices.
