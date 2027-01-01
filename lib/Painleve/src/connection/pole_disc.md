# Enclosures on discs containing movable poles

The maker uses the engine's outward-rounded Taylor system. It takes
either an ordinary germ with error bounds on both derivatives or an
exact pole position and a free initial coordinate p. The equation and
the centre are physical. On its proved disc the homogeneous value is
(1,qᵐ), where q and p are holomorphic, and m is the order of the pole.
Consequently the principal chart has no loss of accuracy when q vanishes.

## Algebra at the accessible divisors

For I, and more generally u″ = 6u² + az + b, set u = 1/q². Then

    q q″ = 3(q′²−1) − (az+b)q⁴/2.
    H = az+b + a q + 4q²p,
    q′ = 1 + q⁴H/4,
    p′ = −q(az+b+2a q+12q²p)H/16.

The last line follows by differentiating the preceding line and
cancelling q⁷. At an ordinary point either square root works, with p
fixed by q′. Use the one with smaller |p|. At q=0 the derivative is 1.
For ℘ take a=0, b=−g₂/2. Then q′²=1−g₂q⁴/4−g₃q⁶/4 by the first
integral, so p=−g₃/8 at the pole. Equivalently substitution shows
the first integral is constant and has that limit there.

For II through VI set q=1/u, v=q′=−u′q². If the scalar field is
u″=D u′²+E u′+G, the equation in these variables is

    v′ = (2/q−D/q²)v² + E v − q²G,

with the coefficients evaluated at u=1/q. Put v=F+qⁿp. The table
lists n and F. Either sign of a square root gives one chart.

| Equation | n | F |
|---|---|---|
| II | 4 | A + Az q²/2 + (Aα+1/2)q³, A=±1 |
| III | 2 | A + (1+α/A)q/z, A²=γ≠0 |
| IV | 3 | A + 2Az q + (2−2Aα)q², A=±1 |
| V | 1 | A/z, A²=2α≠0 |
| VI | 1 | A/(z(z−1)), A²=2α≠0 |

To obtain the table, cancel the coefficient of 1/q first. The coefficient
of v² has principal part n/(2q), so the coefficient multiplying a
new term Fⱼqʲ of F in v′−F_z−F_q v is (n−j)F₀Fⱼ at order j−1.
This determines the entries through j=n−1. The next order vanishes.
The remaining right hand side for p′ is the regular quotient

    (v′−F_z−F_q v−n qⁿ⁻¹ v p)/qⁿ.

In V and VI use ((1−cq)⁻¹−1)/q = c/(1−cq) before evaluation.
These are the expressions in pole_disc.jl. Substitution back proves the
scalar ODE wherever the original field is defined. The holomorphic
coordinate system itself never divides by q, including at the free
pole germ (q,p)=(0,p₀). The Picard box must avoid all remaining
denominators. The simple poles have leading coefficient 1/F₀.

## Completeness of the pole list

Use the proof of validated_taylor in the engine, with existence radius
R and read radius r<R. Write q=Σ aₖ ((z−c)/R)ᵏ, ρ=r/R.
If M bounds |q′| on the Picard box, the derivative tail after term n
is bounded on the closed read disc by Mρⁿ/(1−ρ). Take a nonzero
midpoint d of a₁/R. Require

    K = (|a₁/R−d| + Σ₂ⁿ k|aₖ|ρᵏ⁻¹/R + Mρⁿ/(1−ρ)) / |d| < 1.

Integrating along segments shows that z−q(z)/d contracts, so there is
at most one zero anywhere in the disc. If |q(c)|>(1+K)|d|r there is
none. Otherwise find an approximate zero x by Newton iteration and
use only the residual for certification. With E=|q(x)/d|/(1−K),
require |x−c|+E<r. The contraction maps the closed E-ball into
itself and proves existence and the reported location error. If
neither test succeeds, reduce the radius or fail. This proves the
count for every initial state in the germ enclosure.

At any requested point evaluate the interval Taylor polynomials and
add their Cauchy tails before raising q to the power m. For the
homogeneous pair (1,Q) the scale-s chordal distance to (1,Q̃)
is bounded by s²|Q−Q̃|. Absolute state queries use interval division
only away from a zero. The chart inherits the precise meaning of the
input error. Feeding it an empirical Padé germ gives a conditional
bound, while a chain of enclosed germs preserves the theorem.

## When the two simple-pole families coincide

For III with γ=0, α≠0 and V or VI with α=0, take u=1/q² instead.
The quotient test applies to q again and proves a double pole of u.

In III put A²=α/(2z). Evaluate A by its initial value times
the reciprocal of √(z/c), with the square root near 1 on the
Picard box. Direct differentiation gives

    q″=(q′²−α/(2z))/q−q′/z−βq³/(2z)−δq⁵/2.
    q′=A+q/(2z)+q²p,
    p′=−3p/(2z)−qp²−βq/(2z)−δq³/2.

Here A′=−A/(2z) cancels the apparent resonance. At the pole
q″ vanishes, so the leading coefficient is 2z/α and the residue
is zero. When both α and γ vanish, balancing the double pole
of the logarithmic derivative equation excludes a pole.

For V and VI use p=q′ directly. Substituting q² for the reciprocal
in the simple-pole derivation cancels the kinetic term 2p²
against the derivative of 2qp. With a=1−q², b=1−zq², L=z(z−1)
the remaining equations are

    V:   p′=−2qp²/a−p/z−q(βa²/z²+γ/z+δ(1+q²)/a)/2,
    VI:  p′=−qp²(1/a+z/b)−((2z−1)/L+q²/b)p
              −qab(βz+γ(z−1)/a²+δL/b²)/(2L²).

A free derivative p₀≠0 gives leading coefficient 1/p₀² and
residue −p′/p₀³. The pole list contains midpoint estimates of
the Laurent data. The certified error on a feature is for
its location.

## Both residues in one disc

For V and VI with α≠0, `PoleDisc(branch=:pair)` uses the pair
test in [pole_array.md](pole_array.md). The initial state can be
any regular germ in the chart. Set q=1/u, v=q′, L=z for V and
L=z(z−1) for VI, and lift H=(v²−2α/L²)/q. In either equation

    q′=v,   v′=H/2−L′v/L−qB,   H′=−2L′H/L−2vB.

Indeed the derivative of v²−2α/L²−qH is −2L′/L times itself.
For V the regular B is given in the pair test. For VI, writing
a=1−q, b=1−zq and D=βz+γ(z−1)/a²+δL/b², the reciprocal equation is

    v′=v²/(2q)−(1/a+z/b)v²/2−(L′/L+q/b)v−abα/(qL²)−qabD/L².

After substituting v²=qH+2α/L² the identity
(1−ab)/q−1/a−z/b=−q(z+1/a+z²/b) gives

    B=(1/a+z/b)H/2+α(z+1/a+z²/b)/L²+v/b+abD/L².

The lift is analytic at either zero of q. The constraint forces
v²=2α/L² there. Since this is nonzero both zeros are simple.
Rouché and the two disjoint contraction discs certify exactly two
poles and both locations. `examples/connection_pole_pairs.jl`
recovers each separately with the single-residue lift as well.
