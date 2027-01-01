# Capabilities

What the package is meant to do, and what is on `main`. What it is all for is in `PRD.md`: the
Painlevé Project as the goal, and three stretch goals.

| | Capability | What it is | State |
|---|---|---|---|
| C1 | Series | Truncated power series arithmetic and coefficient recurrences | merged |
| C2 | Jets | Taylor coefficients of a solution, from a problem and a germ | merged |
| C3 | Kernels | Taylor, Padé and tau approximants built from a jet | merged |
| C4 | Geometry | Domains, depth, a spatial index, an exact test that discs cover a target | merged |
| C5 | Charts and atlas | Charts, the atlas and the calculus of charts | merged; Padé charts contain their poles, tau charts do not yet |
| C6 | Growth | `cover!`: growing an atlas over a target | merged; charts are built on all threads, and the atlas does not depend on how many |
| C7 | Error budgets | Inherited error along lineages; verification of an atlas | merged for Padé and Taylor charts: every read and defect of E1, L2 and L4 within its estimate |
| C8 | Spines | Boundary-value charts between two germs | not started |
| C9 | Asymptotic charts | Charts from expansions at infinity | merged for equations of order two with an algebraic leading term: `Asymptotic`; one chart holds the sector out to infinity |
| C10 | Dispatch | Choosing a chart maker for each region | merged for series and continuation: `Dispatch`; the spine is not in it |
| C11 | Sheets and monodromy | Multivalued solutions | not started |
| C12 | Algebraic curves | Atlases of algebraic functions | not started |
| C13 | Validated charts | Error bounds that are theorems | not started |
| C14 | Performance | Threaded growth, fast reads | growth, `poles`, `defects` and reads of many points use all threads; garbage collection takes about a third of growth |
| C15 | Painlevé library | The six equations and their named solutions | not started |

# Targets

Each is "`main` computes X, checked against Y", with a script in `examples/`
that prints the comparison. Whoever lands one writes the measured numbers in
its row. A track has one driver, who takes its targets end to end and then
makes them harder.

## E: the engine (C5, C6, C7, C14)

| | `main` computes | checked against | State |
|---|---|---|---|
| E1 | An atlas of ℘ (`u″ = 6u²`) on a 60 × 60 box, about 560 poles: every pole to `1e-13`, every read to `1e-12` on the sphere (`DESIGN.md` §3), and absolute reads to `1e-12` outside the small discs the charts report. Then the same in 256-bit arithmetic to `1e-60`. | the closed form by lattice reduction | Done: `examples/weierstrass_atlas.jl`, on 32 threads. Float64, [20/20]: 563 of 563 poles, position error at most `4.0e-15`; reads `3.1e-15` on the sphere, `2e-13` absolute outside discs of radius 0.15 to 0.50; 2683 charts (4.8 per pole) in 0.3 s, and in 1.7 s on one thread. 256 bits, [56/56]: 563 of 563 poles, position error at most `3.2e-63`; reads `4.0e-63` on the sphere, `3.4e-61` absolute; 2697 charts in 106 s and poles in 18 s. No overlap above its estimate |
| E2 | Painlevé I, `u(0) = 0`, `u′(0) = 1.8518`, on `[−100, 100]²`, tens of thousands of poles. Whether the front beats a fine random path network in accuracy per chart (`DESIGN.md` §6). | a 256-bit reference built another way, and a second atlas built differently | open |
| E3 | The predicted error of every chart and every read of E1 and E2: never below a tenth of the true error, with lineages chosen for least inherited error. | the closed form; Lean `optimal_of_relaxed` | Done for E1: every prediction is at least 3 times the true error, for poles and reads, and in the median 8 times; for 1 % of the reads it is over 70 times. 20,113 overlaps, none above its estimate (at most 0.75). Growth follows the least inherited error. E2 open |
| E4 | Every law of `DESIGN.md` §2 (`restrict`, `pullback`, `map`, `glue!`, `merge`, `compare`, `nerve`) as a property test with tolerances. | the Lean theorem of each law | open |
| E5 | An atlas of ℘ over 100,000 poles in under a minute on the capped machine, and ten million reads a second. | E1's accuracy, unchanged | Done on 32 threads, except reads at random points: `examples/weierstrass_atlas.jl 402 53 24`, 804 × 804, [24/24]. 100,425 of 100,425 poles, position error at most `6.6e-14`; reads `1.9e-16` on the sphere, `1.4e-13` absolute; 374,497 charts in 40 to 43 s and poles in 12 s. Ten million reads take 0.29 s on a grid and 1.1 s at random points, where most of the time is memory misses. 3.3 million overlaps, none above its estimate |
## M: makers that need no good germ (C8, C9, C10)

| | `main` computes | checked against | State |
|---|---|---|---|
| M1 | The Hastings–McLeod solution of Painlevé II on the real line and in the plane, where continuation from a germ is hopeless. | Tracy–Widom `F₂` from a Fredholm determinant of the Airy kernel | Real line done: `examples/hastings_mcleod.jl`, one `spine` of 32 panels on `[−36, 23]`, `(q, q′)` to `1e-44` against the Airy determinants at `x = −10 … 4`. Plane done: `examples/painleve_ii_plane.jl` builds `hastings_mcleod()` and `ablowitz_segur(1/2)` from their conditions at infinity, and checks them against the Airy determinant at complex `x`. Float64, 40 × 40: 2292 and 3277 charts in 4.5 and 1.9 s, with 358 and 854 poles. 48 reads on `|x| < 8` within `7.2e-16` on the sphere, the poles with `|x| < 9` within `5.3e-16` of the zeros of the determinant, and as many in a 14 × 7 rectangle as its winding says (7 and 17). 80,438 overlaps, none above its estimate. 256 bits, 20 × 20: 418 charts in 14 s, 48 reads within `1e-44`, 13 poles within `1.2e-45` |
| M2 | The tritronquée solution of Painlevé I on the whole plane with no hints: asymptotic charts in the pole-free sector, continuation in the pole field, dispatch between them. | its asymptotic series with a remainder bound; a 256-bit reference; the first poles in the literature | Done: `examples/tritronquee_atlas.jl`, from the equation and `u ~ -√(z/6)` alone. Float64, tol `1e-13`, 200 × 200: 45,889 charts in 7 s, 112 of them from the series, and one chart out to infinity. Reads within `1.1e-15` of the reference on `|z| < 7.9` and within `1e-16` of proved bounds out to `1e8`; the published poles to `1.2e-16`; 723,233 overlaps, none above its estimate. 256 bits, tol `1e-34`, 48 × 48: 4534 charts in 148 s, reads within `4.5e-41`, the first pole to `1.8e-47`, 117,953 overlaps, none above. By the law of `DESIGN.md` §3 the two makers do not meet at `1e-61` in 256 bits (not run): that takes 512-bit germs or the Laplace sum of M3 |
| M3 | An atlas on the Borel plane of the formal series of Painlevé I: the singularities and the Stokes constant. | the closed forms | Done: `examples/painleve_borel_atlas.jl`. From 240 terms the singularity to `2e-76` and the Stokes constant to `6e-72`; two turns about the singularity return the value |

## R: Riemann surfaces (C11, C12)

| | `main` computes | checked against | State |
|---|---|---|---|
| R1 | The monodromy of `log`, `z^α` and Gauss's hypergeometric equation from the nerve of an atlas. | the closed forms in Gamma functions | Done: `examples/monodromy.jl`. `log` return defect `6e-17` (`2e-78` in 256 bits), `z^(2/7)` `2e-16` (`3e-77`), Gauss matrices `3e-15` (`4e-76`) |
| R2 | An algebraic solution of Painlevé VI as an atlas with sheets: its branches and the permutations around 0, 1, ∞. | the explicit parametrisation and the classified orbit | Done: `examples/pvi_named.jl`, `pvi_algebraic(name)`. Five solutions with an exact parametrisation, from the value and derivative at one point: 2, 3, 4, 4 and 7 branches, for Klein's solution with cycles [3,2,2] about 0, 1 and ∞, genus 0, 208 charts. The cycles are those of the exact factorisation, and every branch is one root at 40 points. Picard's and Hitchin's solutions at torsion points of order 3, 4, 5 and 7 have 4, 2, 12 and 24 branches, genus up to 4, with the permutations of the exact orbit. Hitchin's at generic (a, b): 17 sheets, 1930 charts, 5 s. All reads within `8.2e-15` of Arb and at most 0.89 of the stated error. `examples/pvi_finite.jl`, `pvi_algebraic(group, n)`: every solution with the binary tetrahedral, octahedral or icosahedral monodromy group, enumerated from the multiplication table: 4, 11 and 42 classes. From the character of one branch by Jimbo's formula and continuation all 57 close with the permutations of the group, up to 72 branches of genus 7 (2245 charts, 13 s), and the traces computed again from the last branch agree within `2e-21`. Open: the finite orbits without a finite group beyond Klein's. Also on `main`: PVI monodromy data is on `main`: `examples/pvi_character.jl`, braid action to `3e-15`, Jimbo against nonlinear continuation to `3e-14`; `pvi_log.jl`, five sheets to `1e-15` |
| R3 | For a plane algebraic curve: Puiseux charts at the branch points, the monodromy group, the genus and the period matrix. The Klein quartic and Fermat curves to 50 digits. | Riemann–Hurwitz; Beta-function periods; the closed-form period matrix | Puiseux charts and genus done: `examples/puiseux.jl`, Klein quartic and Fermat `d = 4, 6, 11`, relative error at most `4e-120`. Monodromy group and period matrix open |

## V: validated charts (C13)

| | `main` computes | checked against | State |
|---|---|---|---|
| V1 | Charts whose error bound is a theorem: ball arithmetic through series and jets, and an enclosure of the true solution on a disc that contains poles. | the closed form of ℘ lies in every enclosure, and the enclosures are tight to `1e-10` | In progress. Ball series and jets, `validated_taylor` on regular discs. In Lean: a posteriori enclosures, a disc zero test, pole coordinates, exact packed arithmetic (`PadeTaylor/Validated/`). `PoleDisc`, `examples/connection_pole_discs.jl`. Two ℘ lattices at 384 reads within 6.82e-58 chordal. All six equations across the pole, maximum proved location radius 8.08e-75. Includes coalesced double poles in III (γ=0), V and VI (α=0), checked against scalar Padé continuation within 2.17e-51 chordal. `CertifiedContinuation`, `examples/certified_atlas.jl`, PI from its two vanishing Stokes multipliers, one closed box in 193 certified discs, pole −2.3841687695688165 within 1.67e-49 of the computed centre. |
| V2 | A theorem checked by Lean's kernel: digits of a Painlevé I solution at a point beyond several poles, and the number of poles in a box, from a certificate that Julia writes. | `scripts/validated/prove-painleve-box`, [proof](scripts/validated/painleve_box.md) | On main for u″ = 6u² + z. Initial data (100,−1/200) at 0. Exactly 3 poles on [0,0.7] × [−0.0001,0.0001], u(0.7)=126.715698421875219238960879139605 within 1e-30. Kernel checked 113 glued discs in 95 s. Independent 256-bit atlas of 15 charts agrees within 1.07e-31 in `examples/connection_pi_certificate.jl`. |
| V3 | In Lean: every solution of Painlevé I, II and IV is meromorphic on ℂ, and its τ function is entire. De Montessus de Ballore's theorem for rows of the Padé table. The error bounds behind Padé and tau charts. | Lean | In progress. Regular-disc bounds `Bounds.taylor_of_deriv`, `taylor_inexact`, `pade_inexact`, `quotient`, `ratio`, `ode_taylor`, `ode_pade`, `ode_thickens`, `derivative_inexact`. Padé contact and interpolation `Pair.cleared_error`, `Montessus.hermite_bound`, `Cleared.residual_bound`, `Cleared.relative_bound`. Complex IVP `exists_holomorphic_ivp`. Entire τ from principal parts `existsUnique_tau_normalized`, `exists_logDensity_tau`, `exists_tau_finite`, `tau_eqOn_of_density`, `hasLogPole_of_factor`, `exists_simplePole_tau`, `exists_doublePole_tau_section` |

## L: the Painlevé library (C15)

| | `main` computes | checked against | State |
|---|---|---|---|
| L1 | All six equations with their τ densities, named solutions and Bäcklund transformations as `map`. | the items below | In progress. The six equations and the coordinates that open their fixed singularities are in `lib/Painleve` (37 checks). τ densities, Hamiltonians, σ-forms and the Bäcklund generators are drafts on `salvage/l1l3-library`: τ tests 100 passed, 34 failed, 52 errored; Bäcklund untested. Named solutions open |
| L2 | The pole fields of the rational solutions of P II to P VI. | the roots of the Yablonskii–Vorob'ev, Umemura and Okamoto polynomials, to `1e-12` | Oracles done: `examples/painleve_rational_oracle.jl`, exact polynomials with ODE residual exactly zero (P II `n = 30`, P IV Okamoto `n = 19`, …), roots enclosed to `1e-137`. Atlases done: `examples/painleve_rational_atlas.jl`, six cases from P II `n = 10` to P VI `n = 10`: 276 of 276 poles to `5.6e-16`, residues to `1.2e-14`, reads to `4.6e-15`, 81 to 657 charts. By name: `pii_rational(n)`, `piii_rational`, `piv_hermite`, `piv_okamoto`, `pv_rational`, `pvi_rational` are atlases that take fresh germs from the closed form where continuation is used up, so they cover any box: `pii_rational(20)` on 40 × 40 in 5 s with 3408 charts, six of them fresh |
| L3 | A Bäcklund transformation applied to an atlas agrees with the atlas of the transformed equation built directly. | `compare`, within the stated errors | open |
| L4 | The classical solutions: Airy for P II, Bessel for P III, parabolic cylinder for P IV, Kummer for P V, hypergeometric for P VI. | `SpecialFunctions` and 256-bit series | Closed forms done: Hankel determinants up to 11 × 11 in any precision, ODE residual below `1e-72` at 256 bits, poles to 50 digits (193 checks). Atlases done: `examples/painleve_classical_atlas.jl`, twelve cases with `n` up to 3: 229 of 229 poles to `5.4e-16` (with `n = 1` the 69 of the first trial), reads to `5.5e-15`, 39 to 188 charts. By name: `pii_classical`, `piii_classical`, `piv_classical`, `pv_classical`, `pvi_classical`, in the same way |
| L5 | The general solutions of P III, P V and P VI at generic parameters on their Riemann surfaces, several turns deep around the fixed singularities, pole fields included. | Picard's closed form (P VI with θ = 0); for generic parameters `examples/oracles/paths.jl`, an integrator that shares no code with the engine, and its contour integral that counts the poles | Done, in Float64 and in 256 bits; no stated error was below the true one. **P VI, Picard** (`examples/pvi_surface.jl 4 5`): 177 sheets, words of up to 4 loops and 5 turns either way about 0, 1 and ∞, 190,814 charts in 211 s on 40 threads; all 14,949 double poles, none spurious, to `1.9e-15`; reads to `4.0e-15`; 2,441,998 overlaps, defect/stated at most 0.49, and 0.73 on the sides between sheets. 15 sheets in 256 bits: poles to `1.5e-55`. **P VI, generic** (`examples/pvi_generic_surface.jl`): 75 sheets, 13,549 charts in 36 s on 22 threads, 1537 poles, on each sheet the number the contour integral gives; positions to `2.3e-16`, reads to `9.6e-14` (true/stated at most 0.50). 15 sheets in 256 bits: 82 poles to `1.7e-60`, reads to `1.9e-53`. **P III and P V, generic** (`examples/piii_pv_surface.jl`): four turns, `exp(-1) ≤ |z| ≤ 90`. P III: 70,865 charts in 25 s on 34 threads, 16,509 poles, contour integral 16509.000000000. P V: 13,016 charts in 15 s, 2690 poles, contour integral 2690.000000000. Reads to `6.9e-15`, positions to `9.3e-16`, 1,167,487 overlaps at most 0.48 of the stated error. In 256 bits on four turns up to `|z| = 12` (`2.5 4 256`): 546 and 125 poles, as the contour integrals say, in 69 s and 45 s on 24 threads; positions to `3.8e-57`, reads to `2.7e-55`. Close to the fixed singularities the critical charts of K3 are not yet joined to these atlases |
| L6 | Every named solution by its name, each from the condition that defines it, in one calling convention. | an oracle for each: determinants, polynomials, Stokes multipliers | In progress: `named_solutions()` lists 24. Done: the tritronquée, Hastings–McLeod and Ablowitz–Segur (M1, M2), rational and classical solutions (L2, L4), and the tronquée families of P I, P II and P IV: `examples/tronquees.jl`, nine cases in Float64. P I and P II on 40 × 40 take about 3200 to 3500 charts with 355 to 905 poles, P IV on 20 × 20 about 9300 to 10,100 with 1689 to 1731. Of 815,000 overlaps none is above 0.44 of its estimate, and no pole lies in a sector of a series. The Stokes multipliers, computed from 12 germs of each atlas, are those that matching implies in all nine cases (K20 to K23), to `3e-21`. Picard's, Hitchin's and the algebraic solutions of P VI: R2 |

## K: connection maps (PRD goal 5)

| | `main` computes | checked against | State |
|---|---|---|---|
| K1 | Stokes multipliers of PI, PII and PIV from a germ, with Arb enclosures | tritronquée, Airy Fredholm determinants, trace of local monodromy | `examples/connection.jl`, 256 bits. PI (i,i,0,0,i) within 2.7e-75, largest L¹ radius 1.7e-61. PII (−k,k,0) for k=3/4 and 1 within 8.2e-76, radius at most 5.0e-63. Trace laws for inhomogeneous PII and PIV to 4.7e-74. `examples/connection_oscillatory.jl`, the two-parameter oscillatory chart from the Ablowitz–Segur amplitude and phase at −48 and −44, returned to zero against Airy determinants within 7.7e-68. `examples/connection_clarkson.jl`, PIV(1,0) Clarkson–McLeod from a spectral ratio to 1.1e-75 including the critical value. `examples/connection_kapaev.jl`, the PI tritronquée jump 1.80e-42 at −24, relative bound 2.9e-41 against rotated initial-value solves. A generic real PII germ via the negative ray returns within 3.2e-71 |
| K2 | Stokes and finite monodromy of PIII and PV, enclosed PVI character | local traces and independent nonlinear transport | `examples/connection_regular.jl`, 256 bits. PIII, PV and PVI trace defects below 9.1e-74. Invariant changes over a complex step 3.9e-75, 1.3e-73 and 1.7e-74 respectively, all within their enclosures (largest radius 1.8e-66). `examples/connection_matching.jl`, Kummer and Gauss matching to recover the two powers from the PIII and PV data. On real examples amplitude errors 1.1e-72 and 6.8e-71. Nondegenerate parameters and regular residue gauges |
| K3 | Invert monodromy to germs, charts at the fixed singularities, connection constants | round trips and named solutions | `examples/connection_inverse.jl`, 256 bits. From two multipliers and rough seeds, Hastings–McLeod at zero within 4.6e-38 (radius 7.9e-37) and the tritronquée within 4.7e-33 (radius 1.1e-31). Local branch only. `examples/connection_roundtrip.jl`, local inverses for III, IV, V and VI to 7.3e-57, 5.9e-54, 2.6e-39 and 4.1e-51, largest radius 7.6e-38. `examples/connection_critical.jl`, generic PVI from the enclosed character at z=1/2 to z=exp(−48), relative error 9.9e-9 at leading order and 8.8e-73 through degree 22 (relative radius 1.5e-69), also at 1 and both banks of ∞ to 1.6e-72. PIII and PV power charts against closed forms on two sheets to 6.5e-78. McCoy–Tracy–Wu from the Bessel tail to relative 2.9e-44 |
| K4 | Isomonodromy through pole fields | direct maps at distant points of one atlas | `examples/connection_poles.jl`, 320 bits. Airy edge E=1 across 2000 poles to −446.085 on 4260 charts. The direct local inverse at −446.048, a quarter gap beyond pole 2000, agrees with the origin with combined radius 1.7e-45. A fresh 1706-chart deformation of the far germ back to zero gives the same Stokes data to 4.0e-47, combined radius 6.5e-43. Uses the atlas state estimates on both legs |
| K5 | Fourier sums of conformal blocks at zero for III′₁, V, VI | Ashkin–Teller theta series, refinement | `examples/connection_blocks.jl`, Picard VI normalized τ within 2.9e-75 at 1e-18 and 1e-19 (largest radius 3.6e-49). Absolute tails in both partition size and Fourier index. Conservative domain very close to zero |
| K6 | McCoy–Tang and Its–Kapaev connection formulae | independent real-axis transport | `examples/connection_mccoy_tang.jl`, PV Bose gas (ξ=1.5, 2, 3) from the cubic coefficient at zero to σ and both derivatives at 80 within 8.0e-42 (radius 6.0e-41). `examples/connection_its_kapaev.jl`, PIV for a = 0, 1/4, −1/8 recovers κ to 6.2e-76 (radius ≤ 5.7e-70), leading oscillation within 0.015 at −24, full two-wave state within 1.85e-61 (derivative radius ≤ 9.24e-60). |
| K7 | From the fixed singularities into the sheets of L5 | spectral rereads and seam circles | `examples/connection_surface.jl`, 256 bits. PIII and V over two turns, PVI both finite cusps and both banks at infinity on two sheets. 320 comparisons, max chordal distance 1.22e-40, max defect/stated 0.451. Independent direct maps at the two ends agree to 2.84e-49 (combined radius ≤ 1.70e-39). |
| K8 | The two complex waves of PI and PII | recover both initial values | `examples/connection_waves.jl`, 256 bits. PI at radius 48 on five rays, state radius ≤ 1.36e-50 and return to zero within 8.7e-55. PII with three parameters α (zero, real and complex), each on the three rays. State radii below 6e-52 at distance 48, return to zero within 1.4e-55. |
| K9 | Inverse to a germ without a supplied seed | Fredholm determinant and round trips | `examples/connection_unseeded.jl`, 256 bits. PI and PII from waves including Hastings–McLeod from a rotated ray, PIII, PV and PVI from the small-t chart, PIV by a finite circle solve (error 7.7e-56 within 1.54e-54). Largest certified local radius 1.53e-33. |
| K10 | Distant two-wave inverses | independent outward transport and complex round trip | `examples/connection_wave_reads.jl`, 256 bits. PI and PII shears at −48 agree with the origin to 2.53e-46 and 6.31e-34 (radii 9.03e-40 and 7.31e-32). Two complex PIV parameters recovered at −28 to 5.37e-33 within 2.62e-31. Generic PIV spectral datum via the circle and a distant germ gives the state at −24 within 9.0e-38 (radius 8.51e-34). |
| K11 | The infinite ends of PIII and PV | independent ODE continuation | `examples/connection_irregular_waves.jl`, real and complex pairs at 256 bits. PIII at 256 and 250 agrees to 9.54e-51, PV at 512 and 500 to 2.61e-61. |
| K12 | From spectral data through both ends on one ray | `examples/connection_ray.jl`, 256 bits | PIII and PV from 1e-100 to 1024 through 113 and 139 finite charts. Power and wave continuations at 240 agree within 3e-36, state radius at 1024 at most 1.41e-36. `examples/connection_rotated.jl`, rotation to −i gives the germ to 1.74e-46 and reads −1024i within 6.34e-35. |
| K13 | The algebraic ray at the Hastings–McLeod transition | `examples/connection_hastings.jl`, independent Airy determinant and unstable transport at 640 bits | At −36 the 256-bit barrier enclosure has radius 9.90e-49 and the observed state error is 1.37e-51. |
| K14 | 2,000 consecutive real PII poles with proof, read against a 256-bit atlas | `examples/connection_poles_256.jl`, 6,479 Padé charts | Proved radius ≤3.31e-70. Observed displacement ≤4.22e-41, largest displacement/reported 0.865 after increasing pole location coverage from two to three RMS. Local inverse across 2,136 poles differs by 2.96e-38 within 1.76e-33. |
| K15 | Full decay sectors with one vanishing shear, PI and PII | `examples/connection_sectors.jl`, 256 bits | Both boundary constructions meet at radius 48, combined state errors below 3.03e-50. Across five angles the PII Airy ratio agrees within 7.30e-54. |
| K16 | An unbounded chart for unequal complex waves, including a growing harmonic | `examples/connection_complex_rays.jl`, 256 bits | PI and PII at −256 and −10⁶, Im b=0.2. At −10⁶ the state agrees across orders to 4.71e-66. At −256 independent transverse continuation agrees to 2.94e-73. |
| K17 | Direct spectral charts for the first complex PII pole strings | `examples/connection_pole_array.jl`, two entrance paths per pole | Both signs and a rotated ray. Cells 1000, 1001 and 10000 of a complex PII(1/7) germ, largest combined radius 2.27e-46. `examples/connection_wave_chart.jl` glues the unbounded WaveTail to finite charts for I through V and reads at 10⁶ within 8.08e-55. |
| K18 | Critical charts on spirals with Re σ = 0 and 1 | `examples/connection_oblique.jl`, Picard ℘ | VI traces ±3, 32 and 48 turns. At 1e-72 and 1e-96 the interval comparison gives relative difference ≤5.97e-74. Validated angular transport back from 12 turns to the principal bank at 1e-72 agrees to 1.90e-38 for trace +3 and 3.15e-54 for −3. |
| K19 | First complex pole strings for I through V and paired pole discs for V and VI | `examples/connection_strings.jl`, `examples/connection_pole_pairs.jl` | Cell 1000, I double and III, IV simple within 7.72e-50. Both split V poles in a single disc within 7.43e-44 each. The same maker from regular V and VI germs near z=2 encloses four locations within 6.82e-77 each, checked with separate residue charts. |
| K20 | Lateral matching of the PII positive square-root family | `examples/connection_left_tronquee.jl`, spectral read of independent lateral atlases | At α=1/3 and −1/6, including a complex amplitude, maximum difference 5.71e-67. `pii_left_stokes` and `pii_left_amplitude` use the two Kapaev boundary formulae. |
| K21 | PIV tronquée with q ∼ −2x, both directions between h and the invariant products | `examples/connection_piv_tronquee.jl`, spectral read and saddle/Kummer formula | At (α,β,h)=(1/3,−2/9,1/5), (−1/6,1/7,i/4) all four products agree within 3.32e-68 on the 256-bit atlas. |
| K22 | PIV signed c/x tronquées, both directions between h and the invariant products | `examples/connection_piv_small.jl`, Weber matching and spectral read | At α=1/4, c=1/3, h=1/5 the four predicted products agree within 1.38e-66 at 256 bits. At c=−1/3 with an imaginary amplitude the difference is 3.00e-68. |
| K23 | PIV diagonal tronquées q ∼ −2x/3 from h and back | `examples/connection_piv_diagonal.jl`, saddle on the two sheets and spectral read | At α=1/3, β=−2/9 and h=1/5 the second product is −1.2147607797915412 + 0.3923514024089911i. All products agree to 8.36e-68 over two cases. |

## S: the science the package is for

The programme is [Spectral Universality](https://github.com/tobiasosborne/spectral-universality):
which local laws can be inferred from the singularities we observe?

| | `main` computes | checked against | State |
|---|---|---|---|
| S1 | The Airy edge. For `q″ = xq + 2q³`, `q ~ √(1+e^E) Ai(x)`, the real poles of `q_E` as curves in `(E, x)`, thousands of them to 30 digits, with validated enclosures. | the zeros of the Fredholm determinant `det(I − (1+e^E) K_s)` of the Airy kernel, that is, the entanglement energies of the edge | Done for 1000 curves: `examples/airy_edge.jl 1000 -8 8 300`, in 256 bits. The curves `x_j(E)` on `−8 ≤ E ≤ 8` are charts in `E` built from 194 atlases, 194,000 poles, in 1579 s on 58 processes; the stated error of a read at real `E` is at most `2.5e-34`. Against the zeros of the determinant: at `E = 1` all 1000 poles, down to `x = −281`, within `7.1e-36`, true/stated at most 0.06; a sample of 50 at `E = 7.93` within `1.9e-35` (0.10); off the real axis at `E = 1 + i` within `5e-25` (0.05). A sample of 50 at `E = −7.93` is within `8.9e-35`, which is 2.45 times the stated error, but there the determinant's own zeros move by `5e-35` with a tenth more quadrature points: the oracle decides nothing at that end, and a sharper determinant is open. Ball arithmetic proves, for poles 1 to 300 at `E = 1`, that exactly one level of the edge passes within the stated error of the read and that it is level `j`: 300 of 300, and again for the atlas at `E = 1` itself, whose stated errors are at most `4e-45`. The far poles follow `(2/3)|x|^(3/2) + (3E/4π) log|x| + (3E/2π) log 2 − arg Γ(1/2 + iE/2π) + π/2 = jπ` to `2e-06` at `x_1000`. The determinant side alone: `examples/airy_levels.jl`; the seed at `+∞`: `examples/pii_airy_tail.jl`. Thousands of curves, and proofs beyond pole 300, open |
| S2 | The poles of the Painlevé I tritronquée, thousands of them. | the cubic oscillators with prescribed monodromy that describe them | The poles are computed: 95,627 on 600 × 600 in 90 s of growth and 22 s of `poles`, stated errors at most `3e-13` (`examples/tritronquee_atlas.jl 300`). The check against the oscillators is open. On 200 × 200 growth now builds 4,220 charts that it does not use beside 47,324 it does (6,495 when germs within 0.7 radii came first, now 0.85). Most of that was there before near germs came first: 854 on 100 × 100 then, 785 with 0.85 and 1,001 since small charts wait |
| S3 | The route back to Padé. From finitely many moments `Tr Ωᵐ` of a positive trace-class operator: the poles and residues of `∂_z log det(I + zΩ)`, with a certificate of which poles positivity forces and to what precision a multiplicity is determined. Scaling dimensions and degeneracies of the Ising and other minimal-model tori from `Z(im)/Z(i)ᵐ`, exact and with noise. | the closed-form partition functions | In progress. `examples/moment_pade.jl`: six exact power sums give poles `−17/8, −17/3, −17` with residues 1, 2, 3 exactly. Noise, the positivity certificate and the minimal-model tori open |
| S4 | The test beyond free particles in the programme: the weighted Airy kernel of the XXZ domain wall. | the programme's stated proposal | open |

## A: attack

| | Task | State |
|---|---|---|
| A1 | Reproduce on `main` each defect listed below, and fix it or strike it. | Done for jets, kernels and geometry (`21bbecb`, `60958d1`, `7be2bbe`). What is not struck below is reproduced and open |
| A2 | For everything that lands: an agent of another model family builds its own oracle and tries to break it. | Stopped on 2026-12-31 for quota. Nothing built that night after 18:15 has been attacked |

## Defects reported on what is merged

Struck entries were reproduced on `main` and fixed. The others are reproduced
and open, each with a test marked broken.

- ~~Jets: integer weights overflow before entering the number field
  (`u⁽²¹⁾ = 1` over `Rational{BigInt}` is wrong at degree 21).~~ (reproduced and
  fixed in `rising`, `derivcoeff`, `push.jl`, `doubling.jl`, and `powcoeff`)
- ~~Jets: `u^64 * v^63` at state `(2.0, 0.5)` throws a false overflow, and a unit
  clamp returns 1.0 instead of 2.0 at exponent 2^41.~~ (reproduced and fixed via
  actual-output unit balancing with rollback, derivative scale adjustment, and
  checked `MAX_UNIT = 2^58` unit arithmetic)
- ~~Jets: a right-hand side with a `Float64` specialisation gives a wrong
  coefficient, and a reused workspace gave a wrong jet.~~ (`Float64`
  specialisations in `Opaque`, small-diff, and tiny-`R` traced cases reproduced
  and fixed; pure workspace reuse without a type specialisation did not reproduce
  on `main`, while missed `compare_nearby!` checks no longer mark `ws.checked[]`)
- ~~Kernels: the Taylor and tau error profiles gave false reads on nearly
  symmetric jets. A fix is merged, reported to leave none.~~ (stride ≤ 5 cases
  such as Painlevé I `u(0)=ε`, half-period `℘`, and `tan` verified fixed on `main`)
- Kernels: Taylor `errorprofile` understates by ~3.6e9 on nearly symmetric jets
  with stride > `GAP = 5` (e.g. `(1 + 1e-5 z)/(1 - z^6)` at order 35) and by
  ~248x on conjugate-pole pairs dipping near a node at the end of the jet (e.g.
  `1/(1 - 2 cos(π/100) z + z^2)` at order 99).
- Kernels: `_denoise!` in `PadeKernel` drops a faint `1e-14` pole lane
  (`<= 1024*eps`), leaving `tail = 0`, understating error by ~6.6e5 and admitting
  points with error `4.9e-6` inside `read_domain(e, 1e-10)`.
- ~~Engine: an atlas never owns a pole, since a read disc stopped where the absolute error met the
  tolerance.~~ (fixed for Padé charts: the profile is the chordal distance, `DESIGN.md` §3)
- ~~Growth: `cover!` over a pole field can run for minutes inside the exact cover predicates.~~ (gone: they
  take about 5 % of the time on ℘ and none of the rational or classical cases runs longer than 8 s)
- Charts: tau quotients still carry the absolute error profile, so their discs stop short of poles.
- Painlevé library: `taupoles` stops with "found 15 of 16 zeros" on `bessel_solution(3, 0.37 + 0.21im;
  combination = (1, 0.6 + 0.8im))` over `Box(-1, 2, -3, 3)`, and takes minutes for the parabolic
  cylinder and Gauss solutions with `n = 3`.
- Validated: `validated_taylor` encloses `sin` and `cos`, but its enclosures
  widen from `1e-30` at the centre to `6e-3` at the rim, far from V1's `1e-10`.
- Tests: the full tests have no example for V1. `Twofold` carries the jets and germs of every Float64
  chart now, but has no tests of its own; its compiled `jet!` on `salvage/e-twofold-jet` fails
  with `InconsistentRHS` at the first germ.
- ~~Geometry: four ways to get a false "covered" were found. They are reported
  fixed in the merged code.~~ (verified fixed on `main` against an independent exact rational oracle)
