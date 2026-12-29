# ADR-0029a — Independent diagnostics for the spectral research record

Recorded 29 December 2026 for `padetaylor-dcly`. This documents the scope
of the [research deposit](../../research/README.md). It leaves the
[certified oracle pilot](0029-certified-ball-oracles.md) unchanged.

## Question

How should the pole-count and replica calculations travel with the
programme, including if the Julia project is archived?

## Ground truth

- Fornberg and Weideman give the Airy boundary family and the change in
  real-axis poles at unit amplitude in
  `references/markdown/FW2014_second_PII_exploration_FoCM14/FW2014_second_PII_exploration_FoCM14.md:304–330`.
  The package distinguishes point data from that connection problem in
  `src/PainleveNamed.jl:17–29` and `docs/adr/0008-named-transcendent-constructors.md:44–49`.
- `external/chebfun/padeapprox.m:104–134` computes and trims Padé
  coefficients. The new comparison estimates pole locations independently
  of this algorithm.
- `research/2026-12-29/sources.tex:6–22` lists the determinant, replica,
  torus and Gaussian inputs. `research/2026-12-29/replicas.tex:69–76`
  states the additional physical hypothesis.

## Decision

Keep the dated, self-contained numerical record separate from package tests.
Archive the original input scripts, observations, fits, PDF, TeX and
checksums together with the original download. Keep a working claim
register and new arguments outside that snapshot.

- For the Airy example compare quadrature crossings with complex contour
  moments of the Painlevé II Hamiltonian. The latter start from large
  positive arguments and use fixed strips, independently of the computed
  eigenvalues (`research/2026-12-29/edge.py:50–116`).
- For the Ising example check the spin contraction against a sum of signed
  Gaussian overlaps on small rings. Use numerical compression for large
  rings and retain sensitivity to the projection and finite-size fit
  (`research/2026-12-29/ising.py:25–77,97–154`,
  `research/2026-12-29/covers.py:51–124`,
  `research/2026-12-29/analyse.py:35–84`).

## Scope

The numerical examples are diagnostics. They supply neither a rigorous
enclosure under ADR-0029 nor an implication from microscopic data to
continuum twists. That implication remains open in the
[research register](../../research/dag.md#t0). A future proposal to use
these numbers as package test oracles should first supply independent
error bounds and identify which implementation and parameter conventions
the test would exercise.
