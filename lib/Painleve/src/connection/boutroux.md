# The oblique elliptic sectors of PI

Use the conventions and matching results in
[elliptic.md](elliptic.md). This time let λ=exp(iφ), |φ|<π/5,
x=λ(5t/4)^(4/5), u=λt. The scaled variables are
v=y/√(x/λ), w=y′/(x/λ)^(3/4). Use u for differentiation. Then

    v′=w−2v/(5u),   w′=6v²+λ−3w/(5u),
    P(p)=4p³+2λp+A,   Y=u(w²−P(v)),
    Y′=C(v)−Y/(5u),   C(p)=−(8λp+6A)/5.

The elliptic curve p′=r, r²=P(p) must have purely imaginary
actions J_d=∮r dp on a basis of cycles with periods d=∮dp/r.
The homology labels matter for matching. Merely solving two real
equations in the invariants would not keep track of them.

## Two exact primitives

Put s=u−t₀+h, v=p(s), Y=β(s)+D with β′=C(p). The equations
of [elliptic.md](elliptic.md) hold with t replaced by u and
B by Y. In particular f=Y/(2P)−2p/(5r), g=−Y/5−C f. Away
from symmetry rays the horizontal line need not close on the
torus. There is nevertheless no small divisor problem.

Set Δ=8λ³+27A² and put

    V=−15/(8Δ),
    U=V(32λp²/5−24Ap/5+32λ²/15),
    W=64V λ²/25.

At fixed D the following are exact primitives in s:

    Q_f=U Y/r+V Y²+W p,       Q_g=2pY/(5r).

Indeed writing a dot for differentiation in p gives

    P U̇ − Ṗ U/2 + 2V C P = 1/2,
    U C + W P = −2p/5,
    (2P−p Ṗ)/5 = −P/5−C/2.

These polynomial identities prove both claims on differentiating
once. Lean checks the identities for both equations in
`PadeTaylor.Painleve.Boutroux`. They are also useful for transporting the periods.

## Transport of the marked lattice

Normalize λ to one by p=exp(iφ/2)p₀, B=A exp(−3iφ/2).
This multiplies the periods of the normalized curve by exp(−iφ/4)
and the actions by d=exp(5iφ/4). For its periods P₀ and actions J
at B the Picard–Fuchs equations are

    dJ/dB = P₀/2,       dP₀/dB = −15J/(2(8+27B²)).

For the first identity differentiate under the integral with a
contour missing the roots. For the second, the integral of the
derivative of U/r around the contour is zero. The first algebraic
identity above and ∮ C ds=−2J give ∮ ds/r²=−8VJ, and the period
derivative is −1/2 times this integral. Here U,V,C have λ=1,A=B.

Start with the two marked cycles Ω,c=(Ω+iH)/2 of elliptic.md,
with actions 0,8πi/(5Ω). At a centre B choose R with
D₀=|8+27B²|−54|B|R−27R² positive. On the R-disc both components
have modulus bounded by

    M=(|P₀|+|J|) exp(R(1/2+15/(2D₀))).

This follows by integration along a radius. Equating coefficients
in (8+27B²)J″+15J/4=0 supplies all Taylor coefficients. After
n terms of either series the Cauchy tail is at most M qⁿ/(1−q)
with q=|z|/R at displacement z. Each step transfers the periods
to the *actual* rounded centre used for the next expansion.

To continue from φ₀, let l₁,l₂ be the two complex columns of the
inverse real Jacobian of the map F with entries Re(d Jⱼ).
The rows of the Jacobian are (Re(d Pⱼ),−Im(d Pⱼ))/2.
For an angle change of at most 4ε/5 we have |d−d₀|≤ε.
On the disc of radius r<R the map B↦B−l F(B) has Lipschitz bound

    C₀=Σ |lⱼ|(ε |Pⱼ|/2+15 r Mⱼ/(4D₀)).

Require C₀<1/2 and
Σ |lⱼ|(|Re(d₀ Jⱼ)|+ε|Jⱼ|)<(1−C₀)r, with the old root in
the disc. Thus for every intermediate angle there is a unique
fixed point in this disc and the branch continues. A Newton guess
inside the disc at the new angle has distance at most
Σ |lⱼ| |Fⱼ(guess)|/(1−C₀) from that root. The guesses do not
enter the proof in any other way. This keeps the labels even for
a long chain of steps.

After rescaling, denote the periods by Ω,c, the actions by
J_Ω,J_c and set a=Ω−2c, b=Ω−c. Use t₀ as in elliptic.md.
With ℓ=log(s₄/s₁), the second matching limit, multiplied by λ,
is the function

    β(s)=(8λ/5)(ζ(s)−η_Ω s/Ω)−2J_Ω s/Ω + offset,
    offset=−8λℓ/(5a)−2J_a t₀/a.

To see this use J_d=(3Ad−4λη_d)/5 for any period d. In
particular β′=C(p). The change under d is −2J_d, and
J_c Ω−J_Ω c=8πiλ/5 by Legendre's relation.

## From the matching limits to a finite bound

Exclude discs of radius 0.49 about the pole and the three half
periods in each cell. The tests on Ω,c ensure the shortest period
exceeds 2. Indeed the height h=|Ω| Im(c/Ω)>1 excludes coefficients
of c of modulus at least two, and |Re(c/Ω)|<1 leaves just c,c±Ω
and Ω to check. After reduction, |Im(s/Ω)|<Im τ and |Re(s/Ω)|<2,
so the distance test in the code exhausts all excluded points:
|2s−j c−k Ω|≤0.98 would imply |j|<3 and |k|<7.

From the requested time draw a horizontal path to the right,
replacing chords of excluded discs by their shorter boundary
arcs, in the unperturbed variable s=u−t₀. On this path
|Im(t−t_initial)|≤0.98. Write T=Re t_initial>100. The modulus
of u is at least T−1, and

    ∫ |du|/|u|² ≤ 2/T.

In fact on each detour the arc to chord ratio is at most π/2,
and the change in real projection between any two points in the
disc is less than one. Bound the total by π/(2(T−1)).
Theorems A and B cited in elliptic.md give h_phase,D→0 along
this path, with the sign of the derivative by Cauchy. The inverse
of p is locally regular uniformly away from the half periods,
so the small phase displacement is uniquely defined there.

Take |h_phase|≤1/25 and |D|≤1. Every perturbed point is at least
d=0.45 from the excluded centres. Here are explicit uniform bounds.

* At the pole use the local q=1/√p, q′=√(1+λq⁴/2+Aq⁶/4) through
  q(0)=0. As in elliptic.md, |A|<3/5 gives |q′−1|<1/20 on
  |s|≤1/2 by continuation in |q|<3/5. Thus on |s|=d the modulus
  of p is between (1.05d)⁻² and (0.95d)⁻², and |r| is at least
  1.9/(1.05d)³.
* At a half period with value e, the addition theorem replaces p
  by e+(3e²+λ/2)/(p−e) and r by −(3e²+λ/2)r/(p−e)². This gives
  the other three boundary bounds for |p| and 1/|r|. For fixed Y
  every rational expression f,g,Q_f,Q_g and its Y derivative is
  elliptic, with possible poles only in the excluded discs. Apply
  the maximum principle for each |Y|≤B. It suffices to take the
  largest of the four estimates for each expression.
* Put κ=8π/(5 Im(conj(Ω)c)). The imaginary actions and Legendre
  relation give J_d=iκ Im(conj(λ)d) for any period d. Hence
  β(s)+2iκ Im(conj(λ)s) is harmonic and periodic. Bound its norm
  on the pole circle. There |p−1/s²|≤1/(6d²) by the q bounds,
  hence the same inside by analyticity. Integrating gives
  |ζ−1/s|≤1/(6d). Use β=offset+8λζ/5−6As/5. To return to β add
  2κ times the bound on |Im(conj(λ)s)| from the entrance,
  detours and phase tube. Adding one for D yields B in the code.

Write F,G for the bounds on f,g, Z for that on 1/|r|² and C₀
for that on |C|. The square root through one gives

    h_phase′=f/u+R,       D′=g/u−C R,
    |R|≤E/|u|²,           E=(BZ)²/2,

when BZ/(T−1)<1/2. Set H=F+E/(T−1), J=G+C₀E/(T−1).
Differentiate Q_f/u along the actual path and integrate, using
the boundedness of the primitive, its derivative and the preceding
integral bound. With bars denoting suprema,

    |h_phase| ≤ (3|Q_f| + 2(F H + |∂_D Q_f| J + E))/T,
    |D|       ≤ (3|Q_g| + 2(G H + |∂_D Q_g| J + C₀ E))/T.

As on the symmetry ray strict containment prevents a first exit.
At the target use the local p″=6p²+λ estimate of elliptic.md
with the phase radius plus the error of cell reduction. This
avoids interval differentiation of the elliptic function near a
half period.

## The pole discs

Use the entrance u=t₀+nΩ+m c+0.495. It lies outside all excluded
discs and inside the disc of radius 1/2 about the requested pole
centre. In the proof in elliptic.md replace t by u, B by Y and
g by Y−8λ/(5q). The exact equations are now

    S²=1+λq⁴/2+(A+g/u)q⁶/4+2λq⁵/(5u),
    q′=S+q/(5u),   g′=8λ(S−1)/(5q²)−6A/5−g/(5u).

All inequalities there use only |λ|=1. The limiting q₀ through
zero has positive real part at the real entrance by |q₀′−1|<1/20,
so the principal inverse square root is the right one. This proves
exactly one double pole in the disc and the reported location bound.

## Returning from the constants

For supplied t₀ and offset O the independent logarithms are

    ℓ=−5(a O+2J_a t₀)/(8λ),   log(i s₁)=(2πi t₀−bℓ)/a.

Exponentiate to recover s₁,s₄. The cyclic identity
s_{j+3}=i(1+s_j s_{j+1}) gives the other three by division
only by those nonzero shears. Undo the permutation of the selected
sector before using the inverse spectral map. For a direct germ
far out, first round the requested physical point to the working
coordinate type, then evaluate its inverse time map in ball
arithmetic. Rounding the physical centre *after* reading in time
would lose the data needed to propagate the germ.

## Certified atlases in local units

At a distant pole the physical derivative can be many orders
larger than the value. One lattice cell can be tiny relative
to the centre. Use an affine coordinate d fixed at the initial
time t, with ω the rotation of the chosen solution.

* For PI let X=(5t/4)^(1/5), z=ω(λ X⁴+d/X),
  y=X² U(d)/ω². Then U″=6U²+λ+4d/(5t).
* For homogeneous PII let X=(3t/2)^(1/3), z=ω(λ X²+d/X),
  y=X U(d)/ω. Then U″=2U³+(λ+2d/(3t))U.

In both cases U(0),U′(0) are exactly the scaled state of the
elliptic chart. These equations retain the dependence on d
even when the linear coefficient is very small. The certified
maker receives the two state balls and the two coefficient balls.
It uses their midpoints only in the candidate jet. For PI the
pole system of pole_disc.md already takes an affine forcing term.
For PII the inverse variable q satisfies
q″=2(q′²−1)/q−(ad+b)q. Substitution of

    q′=σ+q²(B+q(C+qp)),   B=σ(ad+b)/2,   C=a/2

gives exactly the same regular p equation as in pole_disc.md.
Thus propagation in these units inherits the proof in
[certified.md](certified.md). When comparing a pole to a lattice
prediction, convert its whole position ball to the local coordinate
using the enclosed origin and step.
