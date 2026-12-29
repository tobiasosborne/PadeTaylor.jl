# A spectral theory of universality

*Scientific vision, 29 December 2026. A question and a set of proposals.
The [register](dag.md) tracks which steps have an argument and which are open.*

A differential equation and initial data used to be the inputs. The locations
of its poles were the answer. Reverse the direction. **Which local laws
could we infer from the singularities we observe?**

The most ambitious version would let a physicist specify a theory by the
outcomes of a family of experiments, an analyst by monodromy and Stokes
data, and a geometer by amplitudes on surfaces with marked cuts. One would
be able to translate between the descriptions, recognize when two systems
agree in the scaling limit, and predict what a new operation on one side
does to the others. Microscopically distinct models could represent the same
continuum theory.

## An example where it already works

At a free-fermion front, let $K_s$ be the Airy correlation operator on the
tail starting at scaled position $s$. For energy threshold $E$ consider

$$
q_E''=xq_E+2q_E^3,\qquad
q_E(x)\sim\sqrt{1+e^E}\,\operatorname{Ai}(x)\quad(x\to+\infty).
$$

The single-particle entanglement energies below $E$ count the real poles
of $q_E$ strictly to the right of $s$. At $E=0$ a crossing means a
half-occupied orbital. Toggling it pairs the many-body Schmidt weights.
The [derivation](proofs/airy.md) uses the spectral meaning and the
Painlevé meaning of the same Fredholm determinant. The
[twelve numerical comparisons](2026-12-29/edge-poles.csv) are an independent
check on the conventions.

The same question occurs in nonlinear waves. In a class of focusing
Schrödinger catastrophes, poles of the Painlevé I tritronquée locate
physical spikes. The poles also have a description in terms of cubic
oscillators with prescribed monodromy. Which deformations preserve a
relation of this kind? See [the note, sources 15 and 16](2026-12-29/sources.tex).

## The square torus test

Suppose only a sequence of vacuum states is available. The apparatus can
permute copies separately on three consecutive arcs $A,B,C$ of one ring.
For a special choice on $4m$ copies the [finite contraction](proofs/replicas.md)
gives the $m$th moment of one positive trace-one operator $\Omega_N$.
It is built from the squared spin partial transpose of $\rho_{AC}$ by
grouping the two $A$ indices and the two $C$ indices together.

The proposed continuum class consists of unitary bosonic two-dimensional
CFTs with equal left and right central charges $c$, a unique vacuum,
a discrete spectrum of finite multiplicities and finite positive-time heat
traces. For each fixed integer $m\ge1$, take the size $N$ to infinity
at fixed positive arc fractions. The [covering argument](2026-12-29/replicas.tex)
suggests

$$
\lim_{N\to\infty}\operatorname{Tr}\Omega_N^m
=\frac{Z(im)}{Z(i)^m}.
$$

The four-copy surface is square. The longer surfaces cover it without
additional branching. The difficult physical step is to show that the
lattice junctions converge to the prescribed twists with local factors
that cancel on these covers. Dependence of the limiting ratio on the arc
fractions would challenge that identification. A critical Ising calculation
tests two moments and two skew covers. Changing the fitted finite-size
exponent changes the intercept appreciably. See the [raw ratios](2026-12-29/equal.csv),
[unequal cuts](2026-12-29/unequal.csv) and [fit sensitivity](2026-12-29/fits-equal.csv).

If all moment limits hold, a Taylor series of measured moments gives a
meromorphic function

$$
F_N(z)=\partial_z\log\det(I+z\Omega_N)
      =\sum_{m\ge1}(-z)^{m-1}\operatorname{Tr}\Omega_N^m,\quad |z|<1 .
$$

In the limit the ratios of pole locations give total scaling dimensions
including descendants, and residues give multiplicities. This is the
[route back to Padé](proofs/spectrum.md). Finite noisy moments pose a
different inverse problem. Which poles are forced by positivity, and at
what precision can a multiplicity be certified?

## Three fixed cuts and arbitrary topology

Allow every permutation of the copies. Relative permutations around the
three junctions multiply to the identity. Conversely, for $abc=1$, arc
labels $1,a,ab$ give that triple. Connected covers correspond to transitive
triples. Their branch values can be placed at $0,1,\infty$.

Belyi's theorem identifies the compact curves admitting such covers with
those defined over $\overline{\mathbb Q}$. Those curves are dense at each
genus. If the measured overlaps determine consistently normalized partition
functions on them, continuity would give all genera. Applying the
[reconstruction theorem](https://arxiv.org/abs/2607.01322) then requires
the full hypotheses on a Euclidean partition function, including reflection
positivity. One must still show that the lattice measurements supply these
data and specify the desired notion of equivalence.

Even the torus offers a test of transfer. Index-$m$ sublattices of
$\mathbb Z[i]$ give $4m$-copy experiments. Summing the appropriately
normalized ratios with multiplicity gives a weight-zero Hecke average
[as described on page 8](2026-12-29/universality.pdf#page=8).
An eight-copy experiment for the rotated square $(1+i)\mathbb Z[i]$
would calibrate $1/Z(i)$. An average alone does not establish a Hecke
eigenfunction or a physical action of the Galois group.

## The programme beyond the examples

1. **Recognize.** Derive analytic continuation data from scattering, symmetry
   and boundary conditions before fitting the observable. For a fixed probe,
   can the auxiliary problem retain bounded rank as the cutoff is removed?
   Characterize when a continuous scattering density is necessary.
2. **Realize.** Given candidate amplitudes, characterize which come from a
   positive local quantum theory and construct one. Gram positivity of
   replica overlaps, composition, factorization and consistent sewing are
   constraints. Recovering a distinguished inclusion of local algebras
   requires its own [marked measurements](neighbours.md).
3. **Transfer.** Predict how physical fusion, boundary changes and scaling
   crossovers act on the analytic data. Seek settings in which a
   renormalization-group crossover is the confluence of singularities of
   an auxiliary linear problem. Test connection constants and exponentially
   small terms that were not inputs.
4. **Reconstruct quantitatively.** With explicit separation and tail
   assumptions, bound the copies, system size and precision needed for an
   energy cutoff and accuracy in basis-independent field products. Density
   gives no rate. Even convergence of all fixed moments can lose entropy
   in an unresolved spectral tail.

## A test beyond free particles

For the pure domain wall of the XXZ chain in the weak-interaction
crossover of [Krajnik, §5.3](https://arxiv.org/abs/2612.05902), let $K$
be the limiting weighted Airy kernel. The preprint's counting
law concerns $n=1$. Test the stronger proposal on the right tail

$$
Z_n(\zeta)=\operatorname{Tr}(\rho_A^n\zeta^{N_A})
\longrightarrow\det\big[(I-K)^n+\zeta K^n\big].
$$

For $n=2,\zeta=-1$ this predicts equality of the limiting parity-weighted
purity and the mean parity. Failure would identify information invisible
to particle counting. Success at that one point would leave the full
family of charged moments open.
