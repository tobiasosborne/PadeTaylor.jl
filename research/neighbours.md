# What the neighbouring CFT projects change

*Reading of 29 December 2026. All links pin public revisions.
Status words here report those projects' registers. This survey does
not independently referee their theorems.*

The three-arc question starts with a given vacuum state. The neighbouring
project studies the complementary task of **selecting dynamics from a
fusion category**. These problems meet at the question of what extra
information makes a spectrum into a theory of local observables.

## Three different directions

| Start with | Target | Standing in [cft-anyons at 6765e25](https://github.com/tobiasosborne/cft-anyons/blob/6765e25b8c30acb3d1fc5a60ea1613c561e79c64/research/README.md#L1-L15) |
|---|---|---|
| A supplied completely rational chiral or full conformal net with its dynamics | Neutral fusion rings recovering the vacuum algebras, products and time | [L94, reviewed under its hypotheses](https://github.com/tobiasosborne/cft-anyons/blob/6765e25b8c30acb3d1fc5a60ea1613c561e79c64/research/uniform-inverse.md#L7-L34). Time-zero and covariance inputs and trace-class heat are essential. Sparse sizes, growing couplings and logarithmic range in sites are allowed. |
| An arbitrary nontrivial unitary fusion category | A generating site and one fixed finite-range interaction satisfying the four analytic tests | [PR0 is open](https://github.com/tobiasosborne/cft-anyons/blob/6765e25b8c30acb3d1fc5a60ea1613c561e79c64/README.md#L3-L23). The programme seeks a positive, reflection-positive fixed point with charged insertions. |
| A unitary fusion category, without taking a lattice limit | A completely rational chiral net whose representation category is the Drinfeld centre | [UR0 is open](https://github.com/tobiasosborne/cft-anyons/blob/6765e25b8c30acb3d1fc5a60ea1613c561e79c64/research/realisation/conjecture.md#L5-L17). The [initial drafts](https://github.com/tobiasosborne/cft-anyons/blob/6765e25b8c30acb3d1fc5a60ea1613c561e79c64/research/README.md#L49-L56) have no accepted status. |

[PR1](https://github.com/tobiasosborne/cft-anyons/blob/6765e25b8c30acb3d1fc5a60ea1613c561e79c64/research/reconstruction/principle.md#L36-L71)
is the conditional step in the lattice direction. It assumes spectral
control, local preparation, energy regularity and propagation at one speed.
On common subsequences it gives two nets of local algebras. The neutral
word net remembers the centre. Its **oriented inclusion** in the net
allowing incoming-height measurements recovers the original category up
to monoidal equivalence. The [review](https://github.com/tobiasosborne/cft-anyons/blob/6765e25b8c30acb3d1fc5a60ea1613c561e79c64/research/reviews/reconstruction/principle-review.md#L3-L9)
covers the conditional assertions. Neither that argument nor
[the review of L94](https://github.com/tobiasosborne/cft-anyons/blob/6765e25b8c30acb3d1fc5a60ea1613c561e79c64/research/reviews/uniform-inverse.md#L3-L8)
establishes a regulator for our permutation twists.

## Why this matters here

1. **A torus trace has limited content.** The
   [PR153 and PR154 constructions](https://github.com/tobiasosborne/cft-anyons/blob/6765e25b8c30acb3d1fc5a60ea1613c561e79c64/research/README.md#L275-L276)
   give designed spectra solving the specified closed trace constraints
   and show limits of an inference about propagation after turning a transfer.
   This prevents us from treating a successful thermal-moment test as a
   construction of local dynamics. It leaves the proposed all-genus route,
   with its extra hypotheses, to be tested separately.
2. **The physical marking matters.** The
   [choice of height operations](https://github.com/tobiasosborne/cft-anyons/blob/6765e25b8c30acb3d1fc5a60ea1613c561e79c64/research/reconstruction/principle.md#L28-L34)
   distinguishes a representative within a Morita class. A further question
   for three arcs is whether inserting labelled defects at the cuts could
   recover that inclusion. Ordinary spin partial transpose uses a tensor
   product. Fusion spaces with shared boundary labels need an explicit
   replacement before the finite contraction argument applies.
3. **Two uses of monodromy.** The
   [correlators and positivity direction](https://github.com/tobiasosborne/cft-anyons/blob/6765e25b8c30acb3d1fc5a60ea1613c561e79c64/research/realisation/05-correlators-and-positivity/README.md#L1-L13)
   asks how to select a positive vacuum section, weights and operator products
   given conformal-block monodromy. Our covering permutations and the Stokes
   matrices of an auxiliary ODE are separate objects. Identifying a map
   between them is an open problem.
4. **Two uses of genus.** The
   [arithmetic direction](https://github.com/tobiasosborne/cft-anyons/blob/6765e25b8c30acb3d1fc5a60ea1613c561e79c64/research/realisation/07-genus-and-arithmetic/README.md#L1-L13)
   studies a modular category together with a central charge. Our genus counts
   handles of the replica surface.

The Ising experiment is a diagnostic of a proposed relation for that vacuum.
The neighbouring project's [arbitrary-category goal](https://github.com/tobiasosborne/cft-anyons/blob/6765e25b8c30acb3d1fc5a60ea1613c561e79c64/AGENTS.md#L5-L11)
has a different quantifier. This note claims no advance on PR0 or UR0.

## Three results worth revisiting

- [PR151, the joint vacuum test](https://github.com/tobiasosborne/cft-anyons/blob/6765e25b8c30acb3d1fc5a60ea1613c561e79c64/research/reconstruction/vacuum-return/README.md#L25-L45)
  works on a doubling orbit with an exact trace turn and a uniform heat
  bound. A strict ratio bound above one half at some dyadic aspect detects
  a simple joint vacuum in every closed spectral limit. That ratio uses
  sector traces of a transfer. Our four-copy normalization uses a vacuum
  contraction. Equating them would need a new argument.
- [PR176, cylinder entropy](https://github.com/tobiasosborne/cft-anyons/blob/6765e25b8c30acb3d1fc5a60ea1613c561e79c64/research/README.md#L298-L298)
  gives integer Rényi bounds in a line state. The comparison needed to get
  the logarithmic mutual-information bound around a ring is an additional
  hypothesis. The order of the limits matters in both investigations.
- [PR184, step CA1](https://github.com/tobiasosborne/cft-anyons/blob/6765e25b8c30acb3d1fc5a60ea1613c561e79c64/research/reconstruction/charged-probes/charged-access.md#L5-L30)
  realizes the squared modulus of a specified charged amplitude as a
  bounded ordinary tensor in a doubled system, using a matrix and its
  complex conjugate. The [review](https://github.com/tobiasosborne/cft-anyons/blob/6765e25b8c30acb3d1fc5a60ea1613c561e79c64/research/reviews/reconstruction/charged-probes/ca-opus.md#L1-L14)
  separates CA1 from the stronger access results. A concrete question for
  [M1](dag.md#m1) is whether mixed insertions in a replica experiment
  retain relative phases and multiplication of charged fields. Knowing
  the modulus of just one amplitude cannot do this.

## How the working practices fit together

- The research repository keeps a [claim register](https://github.com/tobiasosborne/cft-anyons/blob/6765e25b8c30acb3d1fc5a60ea1613c561e79c64/research/README.md#L1-L15),
  a separate handoff and a [worked Lamport proof](https://github.com/tobiasosborne/cft-anyons/blob/6765e25b8c30acb3d1fc5a60ea1613c561e79c64/notes/formalisation.md#L81-L109).
  It requires [a different model for a signed review](https://github.com/tobiasosborne/cft-anyons/blob/6765e25b8c30acb3d1fc5a60ea1613c561e79c64/AGENTS.md#L73-L93).
  Its [tests](https://github.com/tobiasosborne/cft-anyons/blob/6765e25b8c30acb3d1fc5a60ea1613c561e79c64/tests/test_register.py#L52-L126) catch malformed rows,
  cycles, missing dependencies and missing review links.
- The [formalisation repository at 271f570](https://github.com/tobiasosborne/cft-anyons-formalised/blob/271f570d1d39bcda2101792d0b3bf0e7d0a7de8a/AGENTS.md#L25-L76)
  separates notation, definitions and external results into TOML databases.
  Typed module interfaces generate an [argument DAG](https://github.com/tobiasosborne/cft-anyons-formalised/blob/271f570d1d39bcda2101792d0b3bf0e7d0a7de8a/dag.md#L1-L15).
  The [review policy](https://github.com/tobiasosborne/cft-anyons-formalised/blob/271f570d1d39bcda2101792d0b3bf0e7d0a7de8a/AGENTS.md#L78-L134) permits one separate
  reviewer of the same model because the next level has Lean and a
  statement check. It distinguishes an accepted Lamport argument from a
  verified formal statement.
- Our [local workflow](WORKFLOW.md) borrows the shared vocabulary,
  question-led notes, dependency checks and one scoped independent review.
  There is no Lean stage here. No neighbouring result or review
  automatically changes the standing of a claim here.
