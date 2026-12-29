# Claims and dependencies

Generated from [results.toml](db/results.toml). See the [review rules](WORKFLOW.md).
An arrow goes from a prerequisite to the step that uses it.
Independent arguments and diagnostics are listed below the graph.
Open steps indicate missing arguments even if their inputs are established.

```mermaid
flowchart LR
  R1["R1 · Finite contraction<br/>proposed"]
  G1["G1 · Rectangular cover<br/>proposed"]
  T0["T0 · Twist normalization<br/>open"]
  S1["S1 · Conditional inversion<br/>proposed"]
  T1["T1 · Thermal moments<br/>open"]
  R1 --> T1
  G1 --> T1
  T0 --> T1
  H1["H1 · Hecke average<br/>open"]
  G1 --> H1
  T0 --> H1
  B1["B1 · All genera<br/>open"]
  T0 --> B1
  S2["S2 · Finite precision<br/>open"]
  T1 --> S2
  S1 --> S2
  U1["U1 · Reconstruction<br/>open"]
  B1 --> U1
```

## A1

**Proposed** · [Do Painlevé II poles count entanglement levels?](proofs/airy.md)

One-particle energies at a free Airy edge, finite real cut and threshold, with strict endpoint conventions.

[edge](glossary.md#edge) · [ER](glossary.md#er) · [PE](glossary.md#pe) · [TW](glossary.md#tw) · [BE](glossary.md#be)

## A2

**Diagnostic** · [Do the Airy and ODE pole locations agree numerically?](2026-12-29/edge-poles.csv)

Twelve crossings at three energies in a fixed window. Floating-point contour integration and quadrature.

[edge](glossary.md#edge)

## R1

**Proposed** · [Does the rectangular contraction give the moments of the three-arc operator?](proofs/replicas.md)

All finite-dimensional spin tensor products, normalized pure state, ordinary partial transpose and positive integer moment order.

[replica](glossary.md#replica) · [rectangle](glossary.md#rectangle) · [operator](glossary.md#operator)

## G1

**Proposed** · [Which surface does the rectangular experiment specify?](proofs/cover.md)

The abstract permutation cover of the marked sphere has rectangular modulus equivalent to $im$. No lattice limit.

[replica](glossary.md#replica) · [rectangle](glossary.md#rectangle) · [SV](glossary.md#sv)

## T0

**Open** · [Which microscopic twists converge with compatible local normalizations?](programme.md#the-square-torus-test)

Fixed positive arc fractions, each permutation word fixed before the limit. Control the relative error, anomaly, orientations and dependence on the chosen covering.

[circle](glossary.md#circle) · [replica](glossary.md#replica) · [JI](glossary.md#ji)

## S1

**Proposed** · [Given the moment hypothesis, do poles and residues recover the circle spectrum?](proofs/spectrum.md)

Conditional implication for positive trace-one operators. The moment hypothesis is an input. No claim that a particular family satisfies it.

[moments](glossary.md#moments) · [pole](glossary.md#pole) · [circle](glossary.md#circle)

## I1

**Diagnostic** · [How do four Ising ratios compare with their torus predictions?](2026-12-29/experiment.tex)

Two moments and two skew covers, equal and unequal cuts. Fits depend on the assumed convergence law.

[replica](glossary.md#replica) · [rectangle](glossary.md#rectangle) · [GI](glossary.md#gi)

## M1

**Open** · [Which marked operations could recover a distinguished inclusion?](neighbours.md#why-this-matters-here)

Formulate the additional data needed to identify an oriented inclusion and its categorical meaning, even given an unmarked theory.

[replica](glossary.md#replica)

## X1

**Open** · [Does the weighted Airy counting law extend to charged moments?](programme.md#a-test-beyond-free-particles)

Pure-wall XXZ crossover. The parity-weighted second moment is the first proposed discriminator. Particle counting alone cannot decide it.

[charge](glossary.md#charge) · [KR](glossary.md#kr) · [BC](glossary.md#bc)

## T1

**Open** · [Do all the thermal moment limits hold for a specified critical family?](2026-12-29/replicas.tex)

The proposed route needs only the rectangular cases of T0. The general lattice-to-continuum inference has no proof here.

[R1](#r1) · [G1](#g1) · [T0](#t0) · [moments](glossary.md#moments) · [circle](glossary.md#circle)

## H1

**Open** · [Do experiments over index-m sublattices give the normalized Hecke average?](programme.md#three-fixed-cuts-and-arbitrary-topology)

All unbranched lifts of the square base, including skew and repeated isomorphism classes. Physical realization remains conditional.

[G1](#g1) · [T0](#t0) · [circle](glossary.md#circle) · [HK](glossary.md#hk)

## B1

**Open** · [Can three fixed junctions supply consistently normalized partition functions at every genus?](programme.md#three-fixed-cuts-and-arbitrary-topology)

Use all transitive permutation triples, a common metric convention and continuity in each genus. Density does not imply stability.

[T0](#t0) · [replica](glossary.md#replica) · [SV](glossary.md#sv) · [BR](glossary.md#br)

## S2

**Open** · [Can spectra be extracted from finite, noisy measurements?](programme.md#the-programme-beyond-the-examples)

Pass from exact limits to certified resolution at fixed dimension cutoff with spectral separation, tail and measurement error assumptions.

[T1](#t1) · [S1](#s1) · [pole](glossary.md#pole)

## U1

**Open** · [Do the three-region vacuum experiments determine the continuum theory?](programme.md#three-fixed-cuts-and-arbitrary-topology)

Reconstruction up to equivalence in the specified bosonic class. Establish the axioms for the recovered family of amplitudes.

[B1](#b1) · [circle](glossary.md#circle) · [MW](glossary.md#mw)
