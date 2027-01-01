# The elliptic interior of PI

For y″=6y²+x consider the interior ray arg x=0 and its fivefold
rotations. One Stokes datum fixes the translate of the limiting
elliptic function. A second one fixes the first correction of
the Hamiltonian. This construction gives explicit finite-distance
bounds without unspecified constants from the matching theorem.

## Normalization and periods

Write t=4x^(5/4)/5, v=y/√x, w=y′/x^(3/4). Use the two matching
limits of Kitaev, Theorems A and B in
[Shimomura](https://arxiv.org/abs/2307.14639). We only use
convergence in fixed-width horizontal strips away from the poles.
The square-root spectral frame of bounds.md has precisely the
matrix (1.2) there. The recessive ray at kπ/5 is the common column
of the frames on either side, with the replacement on its left
given by right multiplication by Sₖ. Thus s₁,s₄ have Julia indices
2 and 5. For ω=exp(2πij/5) apply the same statement to ω²y(ωx)
by shifting the labels by −2j. Require s₁s₄≠0.

Let p(s)=℘(s;−2,−A), P(p)=4p³+2p+A, r=p′. The Boutroux condition
is Re ∮ r² ds=0 on both cycles. Write Ω,H positive and take the
periods Ω and b=(Ω−iH)/2, with a=−iH=2b−Ω. The signs in
the marking in Fig. 1.1 matter. Choose the sheet on which the
cycle about the conjugate pair has negative imaginary period and b has positive
real part. For a period d put η_d=ζ(s+d)−ζ(s). Since

    r² = (2/5)(pr)′ + (4/5)p + (3/5)A,

the action is J_d=(3Ad−4η_d)/5. For the real lattice J_Ω=0
suffices by conjugation. Legendre's relation then gives
J_a=−16πi/(5Ω).

Here is a scalar construction of that lattice independent of any
tabulated decimal constant. Put Q=−exp(−πH/Ω), τ=(1+iH/Ω)/2.
The Eisenstein formulas are

    −2=4π⁴ E₄/(3Ω⁴),   −A=8π⁶ E₆/(27Ω⁶),
    η_Ω=π² E₂/(3Ω).

Hence J_Ω=0 is E₂E₄=E₆ or dE₄/dQ=0 by Ramanujan's identity.
For the identity one can also differentiate the convergent
Eisenstein series. The code brackets a root in (−1/10,0).
In the series for E₄,E₆ and the differentiated series for E₄
the coefficient of degree n before differentiation has absolute
value at most 504 n⁶, using the divisor sums. In the derivative
use 240 n⁵ at degree n−1. For the truncation after index N the
bound 1024(N+1)⁶ 10^(−N) covers all three tails by a geometric
sum. Opposite interval signs prove existence, and the lattice
solves both Boutroux conditions. The uniqueness theorem identifies
it. This gives A=0.49818283261007572844819208046468… for the
polynomial **4p³+2p+A**. The numerical range printed in the
introduction of the cited preprint is inconsistent with this
normalization. No such range is used in the proof.

## Coordinates at infinity

With ℓ=log(s₄/s₁) use the lift

    t₀=(a log(i s₁)+b ℓ)/(2πi),
    β(s)=(8/5)(ζ(s)−η_Ω s/Ω) − 8ℓ/(5a) − 2J_a t₀/a.

The theta derivative in the matching formula becomes ζ minus
its linear part. The shift by the half-period of theta contributes
−πi to the logarithmic derivative, cancelling its additive πi.
Substituting the action identity gives the above β. A simultaneous
change of log lifts has no effect after the corresponding period
translation. To evaluate the zeta difference use the convergent
sine expansion of the logarithmic derivative of theta one. For
u=s/Ω and ρ=|Q|exp(2π|Im u|)<1, the sine tail in units π/Ω
after index n is at most 4ρ^(n+1)/((1−|Q|)(1−ρ)).
First reduce by quasi-periods, each vertical period τ contributing
−2πi to that logarithmic derivative in units 1/Ω.

Write s=t−t₀+h and set

    v=p(s),   w²=P(v)+B/t,   B=β(s)+D.

From the matching limits h,D→0 along any horizontal line on which
the leading p and 1/r are bounded. The derivative sign follows
by Cauchy on a narrower strip. Direct differentiation gives
v′=w−2v/(5t), w′=6v²+1−3w/(5t), B′=−(8v+6A)/5−B/(5t)
and β′=−(8p+6A)/5. Therefore

    h′=f(s,D)/t + R,       f=(β+D)/(2r²)−2p/(5r),
    D′=g(s,D)/t − β′ R,    g=−(β+D)/5−β′f.

The branch through one of √(1+B/(tr²)) gives
|R|≤|B|²/(2|tr²|²) for |B/(tr²)|≤1/2 by rationalizing twice.

**Cancellation over a full period.** Both f and g are Ω-periodic
and have zero horizontal mean for each fixed D. Indeed for D=0
a nonzero mean would give a multiple of log t upon integrating
the corresponding equation. The errors from o(1) changes of s,D
are o(log t) and the zero-mean part has bounded primitive. This
contradicts convergence. To get the coefficient of D as well,
vary the two logarithms of the Stokes data keeping t₀ fixed.
The second logarithm, and hence the constant in β, varies freely.
The two shears are independent local parameters where nonzero
by the cyclic PI relations. The same matching argument now gives
the zero mean with this changed constant. Since the expressions
are affine in D this suffices for every D. This use of the second
matching limit avoids estimating conditionally convergent elliptic
integrals.

## Explicit primitive bound

Start at Re t=T>0. In the closed tube |h|≤ρ, |D|≤1 bound
|p|, |p′|, |p″|, |β′|, |β|+1 from above by P₀,W,M,C,B₀ and
|p′| from below by m>0. For a mesh of n centres on one period
take d=ρ+Ω/(2n). At each centre use Mⱼ=6(|pⱼ|+1)²+1 and
Wⱼ=|p′ⱼ|+d Mⱼ. The strict test d Wⱼ<1 closes the tube about
pⱼ by integration of p″=6p²+1. The minimum of |p′ⱼ|−d Mⱼ
gives m. Bound β from one value by integrating β′ over at most
Ω/2+ρ. Require B₀/(m²T)<1/2.

Denote upper bounds for |f|,|g|,|∂_D f|,|∂_D g| by F,G,F₁,G₁.
Use E=B₀²/(2m⁴), H₀=F+E/T, J₀=G+CE/T. A periodic primitive Q
of f in s, normalized to mean zero, has norm ≤ΩF by integrating
along a horizontal period and subtracting the mean. This applies
simultaneously on every line in the tube since its horizontal
mean is independent of height. Likewise |Q_D|≤ΩF₁. Differentiate
Q(s,D)/t along the actual solution and integrate to infinity.
The endpoint and the integral of Q/t² cost ΩF/T each. The two
terms from h′ and D′ cost (F H₀+ΩF₁ J₀)/T. Consequently

    |h| ≤ (2ΩF + F H₀ + ΩF₁ J₀ + E)/T,
    |D| ≤ (2ΩG + G H₀ + ΩG₁ J₀ + CE)/T.

Require both bounds strictly inside the tube. Starting sufficiently
far out, where the qualitative matching theorem applies, a first
exit on the way in is now impossible. These bounds enclose the
scaled state and its Hamiltonian at the requested finite point.

## Through the first half-unit about any lattice point

Let t* be t₀ plus an integral period combination, d=t−t*.
At d=iH/8 use the previous enclosure. Set q=1/√v with the
sign close to d, and g=B−8/(5q). With S=−q³w/2 the exact
equations in the half-unit disc |d|≤1/2 are

    S²=1+q⁴/2+(A+g/t)q⁶/4+2q⁵/(5t),
    q′=S+q/(5t),   g′=8(S−1)/(5q²)−6A/5−g/(5t).

Use the root through 1 and rationalize S−1. This removes every
singularity at q=0. Check the initial sign and |q−d|<1/40.
Take T=Re t*−1/2>100 and G=|g_initial|+2 with G/T<1/10.
On |q|≤3/5, |g|≤G, |A|<3/5 the first equation gives
|S²−1|<0.08 and |S−1|<0.042. The rationalized equation gives
|g′|<2. Thus |q′−1|<1/20. Every entrance-to-point segment in
the disc has length less than one, so |q−d|<3/40 and |g|<G
throughout by the first-exit argument.

The limiting solution q₀ through q₀(0)=0 satisfies
q₀′=S₀(q₀)=√(1+q₀⁴/2+Aq₀⁶/4), hence the same tube test holds
and q₀=1/√p by the Laurent normalization. It is positive
imaginary on the initial imaginary segment by conjugation and
its initial derivative. On the tube |S₀′|≤1/2 and
|S−S₀|+|q/(5t)|≤(1+G/100)/T, by division by S+S₀. Gronwall
along the segment to zero bounds |q(0)| by
exp(1/2)(|q_initial−q₀_initial|+(1+G/100)/T).
Multiply by 20/19 for the contraction radius of d↦d−q(d).
The derivative bound proves injectivity in the entire disc.
Consequently the radius test proves exactly one simple zero
of q there and one double pole of y. Enclose its position by
mapping the whole time ball to the physical variable.

## Through turning points

Real data put the real axis on a row of poles and half periods.
The first integral does not determine the derivative sign at a
turning point. To read there, enter from the closest horizontal
line at relative height (2j+1)H/8. Divide the vertical segment of
length d into equal subsegments. The same centre bounds for p,p′
as above with radius equal to half a subsegment give suprema P,W
on the entire segment. Reject the read if a tube cannot close.

For κ=√(12P+1) use the maximum norm with weights 1,κ for
(v−p,w−p′). On a tube of radius 1/6 the nonlinear term satisfies
6|v²−p²|≤(12P+1)|v−p|. Hence the Lipschitz bound relative to
the elliptic solution is κ+1/T and the defect is bounded by
(2P+3W/κ)/(5T), T=Re t. Gronwall with the entrance errors gives
the bound U used in `pi_elliptic_read`. Require U<1/6, which
precludes a first exit. In the equation for B−β the forcing
has absolute value ≤(8U+sup|β|/T)/5 and the coefficient has
absolute value ≤1/(5T). One more application of Gronwall bounds
the correction, retaining its accuracy independently of the
large factor t in its definition.
