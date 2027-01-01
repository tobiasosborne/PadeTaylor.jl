# The first complex pole strings of PII

The logarithmic neighbourhood in [waves.md](waves.md) leaves out
the points where one wave is of order √x. Here is a local chart
for those points. It gives a proof of the pole itself even if the
asymptotic predictor is inaccurate.

Write x=−z, t=2x^(3/2)/3, q=√x u, with the same rotation of
q,z as in the two-wave construction. Direct differentiation gives

    u″ + u = 2u³ − u′/t + u/(9t²) + 2α/(3t).

Discard the vanishing terms to predict the first poles. The growing
harmonic is

    A = M exp(iσ(t−b log(3t/2))) / √(3t/2),

where σ=+1 and M=P for the upper string in z, or σ=−1 and M=Q
for the lower. In a bounded neighbourhood of a distant point the
limiting harmonic obeys A′=iσ A. The zero-energy separatrix
u=A/(1+A²/4) has u′²=u⁴−u², solves u″+u=2u³ and starts with A
at A=0. At A=2i(−1)ⁿ the residue in t is −σ(−1)ⁿ, hence
σ(−1)ⁿ in z. Taking a logarithm gives the predictor equation

    t = nπ + σπ/2 − iσ log(2/M) + (b−iσ/2) log(3t/2).

Use the principal logarithms with a fixed marking. The label n
refers to this convention. The iteration only selects three physical
points on the transverse path. It locates an entrance at t+iσD,
a change of coordinate at t+iσ/2 and the trial centre at t.
Use the rounded points themselves throughout.

At the entrance evaluate the exact Stokes-selected wave solution,
including its derivative, by the balanced tail test. Transfer both
balls along the first segment with validated Taylor discs in the
physical coordinate. At the second point compute the entire lift
of the enclosed state to the [regular pole coordinates](pole_disc.md)
with A₀=σ(−1)ⁿ. This only requires a nonzero finite value there.
The second segment uses Taylor discs of that polynomial system. At
the trial centre, apply the disc-wide contraction and pole count tests.
An accepted disc contains exactly one simple pole, whose residue is
A₀ and whose location is in the returned ball. These conclusions
use no error estimate on the separatrix approximation. The remaining
hypotheses are the wave marking and spectral identification in
waves.md. In particular this test does not count poles between cells,
or certify that all sufficiently distant cells will succeed with
one choice of D and of the working precision.

## The other oscillator ends

The same construction works for the other four equations. In the
following table A is the growing harmonic of the *scaled* dependent
variable. It includes the common factor M exp(iσφ)/√t. The table
gives the extra factor, the limiting profile starting at A=0, and
its pole values in the A-plane.

| equation and variable | factor | profile | pole value |
|---|---|---|---|
| I, u=1+q/√(x/6) | √(24/5) | A/(1+A/12)² | −12 |
| II, u=q/√x | √(2/3) | A/(1+A²/4) | ±2i |
| III, r=q/c | 1 | (1+A/2)/(1−A/2) | 2 |
| IV, u=q/x−2/3 | 3^(−1/4) | A/(1−A/2+A²/4) | 1±i√3 |
| V, q | 1 | −((1+A/2)/(1−A/2))² | 2 |

Marks of the rotations and t,φ are those of the wave chart. For
I substitute q=√(x/6)(u−1) and retain u″+u=u²/2. Then
u′²=−u²+u³/3 gives the first entry. For III the limiting equation
for r has r′²=−(r²−1)²/4 at the equilibrium energy. For IV put
v=q/x. The limit is v″=v′²/(2v)+9v(v−2)(v−2/3)/8.
Integrate once by differentiating v′²/v, with v′=0 at v=2/3.
Thus for u=v−2/3,

    u′²=u²(−1−u+3u²/4),   ((1/u)′)²=1−(1/u+1/2)².

For V apply the II profile to (q+1)/(q−1), using the limiting
first integral u′²=u⁴−u² in that variable. Each identity can
also be checked by A′=iσ A. The numerical pole proofs only use
the limit for choosing paths. In particular neither the simple
nor the double-pole counts are inferred from the table.

## The split PV double pole

When α≠0 the limiting PV double pole splits into two nearby poles
of opposite residue. A chart specialized to one residue becomes
singular at the other. Instead take r=1/q, v=r′ and

    H=(v²−2α/z²)/r,
    B=(H+α(3−r)/z²)/(1−r)+β(1−r)²/z²+γ/z+δ(1+r)/(1−r).

Direct substitution gives v′=H/2−v/z−rB and H′=−2H/z−2vB.
The constraint v²−2α/z²−rH has derivative −2/z times itself,
so the entire system is regular across both poles. A single
validated Taylor system transports this lift from the change point
to the predicted centre.

Let ρ be the read radius divided by the Picard radius. Require
the modulus of the quadratic term of the r series at radius ρ
to exceed the sum of all other term norms there plus the Cauchy
tail. Rouché gives exactly two zeros counted with multiplicity.
For each approximate zero x use d a midpoint of v(x), E an upper
bound for 2|r(x)/d|, and M the Picard box bound for |v′|. Require

    (|v(x)−d|+EM)/|d| < 1/2.

Then t−r(t)/d contracts the E-disc about x into itself. Require
both closed discs inside the chart and disjoint. This proves which
two simple poles account for the entire count, with both positional
errors. For α=0 the inverse square root chart proves the unsplit
double pole instead.
