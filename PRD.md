# What the project is for

Recorded on 2027-01-01. `DESIGN.md` says how the package works and `PLAN.md` what `main` computes.
This file says what all of it is for: one goal, and three stretch goals beyond it.

## The goal: the Painlevé Project

In 2010 Bornemann, Clarkson, Deift, Edelman, Its and Lozier asked the community for help with a
[Painlevé Project](https://math.nist.gov/~DLozier/PainleveProject): the Painlevé transcendents
should be as available as the classical special functions are. The goal of this project is to
deliver that. Someone who needs a Painlevé transcendent gets it from this package as they would
get a Bessel function.

Done means all of the following. The letters and numbers are the targets of `PLAN.md`.

1. **Every equation, every solution.** P I to P VI at any parameters: from initial data, an atlas
   over any region asked for, through its pole fields, in Float64 and at any precision, with a
   stated error that holds. For P III, P V and P VI, around their fixed singularities on the
   Riemann surface. (E1 to E3, E5, R1; L5 for the surfaces of P III, P V and P VI.)
2. **The named solutions, from their definitions.** The rational, classical and algebraic
   solutions; the tronquée and tritronquée families; Hastings–McLeod, Ablowitz–Segur and the
   solutions with real poles beyond them. Each is given by the condition that defines it (an
   asymptotic law, a boundary condition, a formula in special functions) and never by pasted
   numbers. (L1, L2, L4, M1, M2, R2, S1.)
3. **Out to infinity.** Charts from the expansion at infinity in every sector where a solution has
   no poles, so that a region may be unbounded. (M2, L8: every named solution is read out to infinity
   on the real line, and `cover!` takes `Outwards(r, α, β)`.)
4. **What one asks of a special function.** The value and the derivative at any point; the poles
   and zeros in a region, with residues; the τ function and the Hamiltonian; fast reads on the real
   line and on grids. (E5; τ in L1; the fast reads in L8.)
5. **The connection problem as a function.** From the data of a solution at one end (its
   asymptotic parameters, its monodromy or Stokes data) to its data at the other, checked against
   the known connection formulae. (M3 has the Stokes constant of P I. The connection maps are K1 to K4.)
6. **Transformations.** A Bäcklund transformation acts on an atlas and agrees with the atlas built
   directly. (L3.)
7. **Trust.** Every solution above is checked on `main` against an oracle built independently, and
   no stated error is below the true one. (E3, A2.)
8. **Use.** A library with these names, documented and registered; tables of the kind the DLMF has
   for the classical functions (poles, zeros, connection constants), generated from atlases; the
   [web viewer](https://tobiasosborne.github.io/PadeTaylor.jl/) as its gallery. (L8. The [tables](docs/tables/README.md) are there; the documentation site and the
   registration wait for the owner.)

## Stretch goals

In this order. Each one needs the goal, and the later ones need the earlier ones.

### 1. Numbers become theorems

With a chart at infinity, the whole plane is covered by finitely many charts. So a statement about
a solution on all of a sector or all of the plane ("no pole in this sector", "exactly 124 poles in
this box", "every pole is real") is a finite check. Give the charts error bounds that are theorems,
and a run of the package writes a certificate that Lean's kernel checks.

Then hard results become certificates that anyone can run again. The pole-free sector of the
tritronquée (Dubrovin's conjecture, proved by Costin, Huang and Tanveer in 2014) is one such
example. Open conjectures about the pole fields of the transcendents come within reach, many at a
time.

The first instance is [a PI box](scripts/validated/painleve_box.md). Julia writes the
certificate and Lean checks three poles and thirty decimal places beyond them (V2).
The local pole charts in Julia now cover all six equations (V1).

The second starts at infinity (V4). Lean's kernel checks that every real meromorphic solution of
`u″ = 6u² − z` with the tritronquée's behaviour along the positive ray has no pole on `[0, ∞)` or
in the closed disc `|z| ≤ 1/4`, and that `u(0)` and `u′(0)` are the known values to 50 decimal
places. Its [first real pole](scripts/validated/tritronquee.md) lies within 10⁻³⁰ of
−2.384168769568816639299145852449, with regularity on the entire real ray to its right.
The same hypotheses give the full open sector `|arg z| < 4π/5`, including zero (V7). Lean
checks [375 discs and their reflections](scripts/validated/tritronquee_sector.md#closing-the-compact-part-with-integers)
to radius four and [an exterior argument](scripts/validated/tritronquee_transport.md) up to
both bounding directions. Run `scripts/validated/prove-tritronquee` for the pole and the
sector. Existence of the solution (V3) remains outside Lean.

### 2. The inversion: from singularities to the law

This is the question of [Spectral Universality](https://github.com/tobiasosborne/spectral-universality):
which local laws can be inferred from the singularities we observe? Given a kernel, a lattice model
or measured spectra, the package continues the data into the complex plane, reads the pattern of
its singularities, identifies the equation behind it, builds that solution on the whole plane, and,
with stretch goal 1, proves the identification.

The prize is a successor to the Tracy–Widom law: the exact universal law of an interacting edge,
found and proved by the machine. The steps are S1 to S4. S1 recovers a known law from both sides,
for free fermions. S4 is the first test beyond them.

### 3. The same for partial differential equations

Follow the complex singularities of a nonlinear PDE with certified charts until they reach the real
axis or provably miss it: blow-up or regularity, proved by atlas. Nothing in the package touches
PDEs. This is speculation, recorded so that it is not forgotten, and it is not in scope before
stretch goal 1 has produced a theorem.

## Scope

The owner is weighing the scope, and nothing in this section is agreed yet. The Painlevé Project is
the goal. The stretch goals are wanted, as stretch.

What each track of `PLAN.md` serves:

| Track | Serves |
|---|---|
| E (engine), M (makers), L (library) | the goal |
| R1, R2 (sheets and monodromy) | the goal: P III, P V, P VI and the algebraic solutions |
| S1 (the Airy edge) | the goal, as a named family of P II, and stretch goal 2 |
| V (validated charts) | stretch goal 1 |
| S2 to S4 | stretch goal 2. The atlas of S2 belongs to the goal; its oracle is extra |
| R3 (algebraic curves, period matrices), theta functions | neither: the general engine |

A rule that would keep the scope, proposed by Fable 5.2 and not yet agreed: the driver works on the
goal. A stretch target is taken when it is also the shortest way to something the goal needs, or
when it can be done behind the driver without holding it up. What serves neither is kept green and
not extended.

The PRD of May 2026 described the previous implementation. It is in the git history, at
`35097c8:archive/PRD.md`.
