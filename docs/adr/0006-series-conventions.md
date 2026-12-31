# ADR 0006 · What a truncated series knows, and which functions it has

Accepted 2026-12-31.

- The order of a result is the order to which its operands determine it. `a / b`
  with a common factor `t^v` loses `v` orders. `derivative` loses one,
  `integral` gains one.
- An operation whose result is not a power series throws `SingularSeries`. A
  leading value that an exact type cannot hold (`exp(1//2)`) throws
  `NotRepresentable`. There is no conversion to floating point.
- Integer powers are repeated products. They work in any ring and for any
  leading coefficient. Miller's recurrence needs fewer products from the seventh
  power on, but divides by `a_0` at every order. It is used for fractional powers.
- Provided: `inv / ^ sqrt exp log sin cos sincos sinh cosh tan tanh atan asin`,
  `derivative integral rescale affine compose reversion`. `tan` and `tanh` have
  their own recurrence, with half of the products of `sin/cos`. On series,
  `acos`, `asinh`, `acosh`, `atanh` and the reciprocals `sec`, `csc`, … are
  absent: each is a one-line expression in the functions above.
- Counts of operations are stated in the docstrings and tested by equality.
