# A spectral theory of universality

**How much of a physical theory can be recovered from the geometry of its singularities?**

Start with copies of a critical ground state on a ring. Keep three cuts fixed,
permute the copies independently on the three arcs, and measure overlaps.
Can these experiments recover the continuum spectrum, the products of fields,
and eventually the theory itself?

[Read the programme](programme.md) · [Read the ten-page note](2026-12-29/universality.pdf) · [Explore the two examples](figures.html)

## What is here

| Question | Where to start | Standing |
|---|---|---|
| Why count Painlevé poles? | [Airy edge](proofs/airy.md) | Proposed deduction from published identities |
| What does the three-arc experiment measure? | [Finite contraction](proofs/replicas.md) | Proposed algebraic proof |
| When does that measurement give a thermal spectrum? | [Torus covering](programme.md#the-square-torus-test) | Lattice-to-continuum step open |
| How do moments give dimensions and degeneracies? | [Spectral inversion](proofs/spectrum.md) | Proposed proof conditional on the moment limits |
| How close are the Ising data? | [Numerical methods and results](2026-12-29/experiment.tex) | Diagnostics, sensitive to extrapolation |
| What can a vacuum tell us about the underlying category? | [Related CFT research](neighbours.md) | An additional question about marked operations |

The [results DAG](dag.md) records the exact scopes and dependencies.
The [glossary](glossary.md) collects symbols, definitions and source locators.
The [working conventions](WORKFLOW.md) explain the proof and review process.
The initial surveys of the neighbouring projects were about their results
and workflow. They did not referee these arguments.

## The record of 29 December 2026

The [snapshot](2026-12-29/) preserves the original exploratory note, its
TeX sources, five Python files, data, fits, environment versions and checksums.
The [original ZIP](2026-12-29/universality-reproduction.zip) contains the same
files under `universality/`. The [reproduction guide](2026-12-29/README.md)
explains the numerical checks. Unpack into a separate directory before
running the calculations, which overwrite their output files.

From the repository root, with Python 3.11 or later, run

```sh
python3 -B research/check.py
python3 -B -m unittest discover -s research/tests
```

These checks use the standard library. The numerical reruns in the
reproduction guide require NumPy, SciPy and mpmath. The PDF rebuild
requires TeX Live. To interact with the figures, open the local
`figures.html` in a browser. It runs offline.

The research directory travels independently of the Julia package and has
no runtime dependency on the neighbouring repositories. The original
Julia investigation remains in the root `RESEARCH.md`. This programme
introduces no change to the package's API or release status.
