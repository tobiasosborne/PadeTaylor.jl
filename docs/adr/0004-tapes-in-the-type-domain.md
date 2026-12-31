# ADR 0004 · A right-hand side is traced once into a tape held by its type

Accepted 2026-12-31.

## Decision

`ODE(f; order)` and `System(f, N)` call `f` with recording numbers. The record is
a list of operations with constants kept exactly (rationals, or expressions of
constants) and rounded once per number type. A linear combination of any length
is one operation, common subexpressions are recorded once, and `exp`, `sin/cos`,
`tan`, `tanh`, `sinh/cosh`, `log`, `atan`, `asin` and powers are one or two each.

The operations are part of the type of the tape. The loop over orders is then
straight-line code with constant operand addresses. With the operand indices as
values, each coefficient went through memory between two operations, which the
serial recurrence cannot hide.

Only tapes of at most four nodes, the length of Painlevé I, over machine numbers inline their kernels.
Longer ones call kernels that are compiled once per operation and number type,
and nothing but `Buffers` is passed to code that does not depend on the
equation. This took the first `Float64` jet of Painlevé VI from 4.0 s to 0.3 s
of compilation. The package compiles the shared kernels when it is precompiled.

`jet`, which computes a single jet, does not compile for the equation at all. It
walks the operations as a list, as do all jets in number types that are slow by
themselves. The size and the order of the equation are then plain values, so a
new equation of any shape costs only the compilation of `f` itself. The bits are
the same. The first jet of Painlevé VI then takes 0.13 s instead of 0.38 s. A
walk costs 94 µs against 6 µs, but a one-off jet spends 700 µs on its workspace
anyway.

## What tracing cannot see

- A branch on a value and a function that is not analytic throw
  `UntraceableRHS`, also when the right-hand side catches the exception.
- State that changes while `f` runs is caught by tracing twice.
- A dispatch on the number type, and a captured variable that changed after the
  trace, are caught by comparing the tape with `f` at the first germ of every
  workspace, and at a second point near it. The germ alone misses `a` in
  `a z + u` at `z = 0`. If the plain formula leaves the range of the number type there, the
  comparison waits for the next germ.

A captured variable that changes after that is not seen. The docstring says so.
An `Opaque` function is compared with its values on plain numbers at every germ.

## No silent fallback

An untraceable function does not fall back to Newton's iteration on its own. The
author writes `Opaque(f)`. The two differ in cost, and a branch is a property of
the equation that its author should confirm.
