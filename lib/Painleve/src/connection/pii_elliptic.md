# The elliptic end of homogeneous PII

Take x=λ(3t/2)^(2/3), λ=exp(iφ), 2π/3<φ<π, u=λt.
Set v=y/(3t/2)^(1/3), w=y′/(3t/2)^(2/3). Differentiating in u,

    v′=w−v/(3u),   w′=2v³+λv−2w/(3u),
    P(v)=v⁴+λv²+A,   Y=u(w²−P(v)),
    Y′=C(v)−Y/(3u),   C(v)=−(2λv²+4A)/3.

The elliptic parameters here are for α=0. We use
[Its and Kapaev](https://arxiv.org/abs/nlin/0108054), in particular
Theorem 2.1, the matrix estimate (7.26) and (8.1). Conjugation
of the Flaschka–Newell system by diag(i,1) converts our gauge to
theirs. On rays π/6 and 5π/6 this gives their lower shears
s₁=−i s[2] and s₃=−i s[1]. For ω=exp(2πi j/3), the spectral
change of variable by 1/ω for ωy(ωx) subtracts 2j from the ray
labels. Require s₃ H nonzero where H=1−s₁s₃.

## Leading term and marked actions

Write m=κ² in their notation. The elliptic integrals K,E in
the code take m as argument. Put γ=i exp(iφ/2)/√(1+m),
a=2K(m)/γ and b=2iK(1−m)/γ. With l=log s₃, h=log H, set

    u₀=(−2a l−b h)/(2πi),       A=mλ²/(1+m)²,
    p=−γ√m sn(γ(u−u₀)|m),       r=dp/du.

This is (2.12). The a-translation changes the sign, the
b-translation preserves it. Thus s=u−u₀−b/2 measures distance
from a pole and p²=℘(s)−λ/3 with lattice a,b. In fact r²=P(p)
gives the cubic for p² immediately. The residue at s=0 is −1
by the imaginary transformation of sn. Evaluate p and r by the
theta quotients of sn and cn dn, after reducing s by both periods
and retaining the sign.

The Boutroux conditions are Re J_a=Re J_b=0 where J_d=∮r² du
over one period of the square. Since

    r²=(pr)′/3+(λp²+2A)/3,

integrating sn² gives
J_a=2λ²((m−1)K+(1+m)E)/(3γ(1+m)²).
Legendre's relation gives J_b a−J_a b=2πiλ/3. These are (2.10)
in the period basis above. Differentiating the action gives
dJ_d/dm=d λ²(1−m)/(2(1+m)³) with d the corresponding period.
Indeed ∂r/∂A=1/(2r) on the spectral curve of p. Equivalently
integrate over the full a-period and divide by two.

Take a numerical Newton iterate m₀ and the inverse real Jacobian
of the two real conditions there with complex columns l₁,l₂.
On a disc of radius δ around m₀ evaluate the two derivative
formulas by complex ball arithmetic. If their variations from
the centre are bounded by e₁,e₂, the frozen Newton operator has
Lipschitz bound C=|l₁|e₁+|l₂|e₂. For its displacement E at m₀,
C<1 and E<(1−C)δ enclose a root within E/(1−C). Check the
branch inequalities of (2.10). The uniqueness there identifies
the marked modulus. This construction keeps away from the cuts
of the elliptic integrals.

## The second matching constant

The diagonal entry gives information not visible in the displayed
leading sn formula. Here is a derivation avoiding new contour
integrals. Denote by T=3t/2 the paper's large parameter. In (8.1)
the coefficient of 1/z in the normalized 11 entry is

    −i(y′²−y⁴−xy²)/(2T^(1/3)) = −i(T A+3Y/(2λ))/2.

By (7.26) and (8.2) the model matrix gives this coefficient up to
O(1/T). We need only the following structure of that coefficient.

* In (5.24)–(5.25) the diagonal algebraic prefactor has no 1/z
  term. The exponential gives a term linear in T−T₀ and the
  extra exponential in (8.2) a term linear in T₀ and c T₀.
  Both T₀ and c T₀ are homogeneous linear forms in l,h by (5.16).
* The theta ratio gives a constant multiple of the logarithmic
  derivative of the even theta function Θ(z+1/2), evaluated at
  V(T−T₀). This follows by using the Abel map expansion immediately
  after (5.26). Its argument is proportional to u−u₀, as in the
  off-diagonal reduction (8.3) to (2.12). It is odd about u=u₀.
  There is no constant left by the denominator since the derivative
  of the even function at zero vanishes.

Consequently after separating the leading linear term the model
for Y is an odd function of u−u₀ plus a homogeneous linear form
in l,h. To fix its derivative, (2.12) and Cauchy give Y=O(1)
on narrower strips avoiding the pole discs. The differential
equation and another Cauchy estimate imply that the derivative
of the model equals C(p) up to O(1/T). The difference is elliptic
(the derivative of the theta logarithmic derivative is elliptic)
and therefore vanishes identically by recurrence of translations
on a compact torus. This argument also fixes any term linear in T.

The odd primitive vanishing at u₀ is Z(s)−J_b with

    Z(s)=(2λ/3)ζ(s)+(2λ²/9−4A/3)s.

Indeed Z′=C(p) and its increment under a period d is −2J_d.
In particular Z(−b/2)=J_b. Changing l by 2πi adds 2a to s,
and changing h by 2πi adds b. Neither changes the actual solution,
so the two increments of the homogeneous linear form must be
4J_a and 2J_b. Thus the second limit is

    Y=β(s)+o(1),    β(s)=Z(s)−J_b+(4J_a l+2J_b h)/(2πi).

Evaluate Z by the logarithmic derivative of theta one as in
[elliptic.md](elliptic.md), adding the linear term −2J_a s/a.
The derivation uses no numerical fit to the ordinary solution.

## The finite remainder

Use s=u−u₀−b/2+η with v=p(s), Y=β(s)+D and the local inverse
through η=0. As in [boutroux.md](boutroux.md) the two right
sides to first order in 1/u are f=Y/(2P)−p/(3r) and
g=−Y/3−C f. This time set

    V=3/(8A(λ²−4A)),   U=4V(λp³+(λ²−2A)p)/3,   W=4λ²V/9.

At fixed D exact primitives are

    Q_f=U Y/r+V Y²+W p²,       Q_g=pY/(3r).

This follows by multiplication from
P U̇−Ṗ U/2+2V C P=1/2, U C+2W p P=−p/3 and
(P−p Ṗ/2)/3=−P/3−C/2 where the dot means d/dp.

Use the same path argument and the same bounds on η,D in
`_primitive_bounds` as in boutroux.md. Here the excluded discs
have radius 0.44, the inner distance after a phase change is
d=0.4 and the three excluded centres per cell are the pole and
both turning points. The fourth half period, a zero of p, is
regular since A≠0. To check the torus estimates consider each
boundary in turn.

* At a pole the local inverse q=±1/p with q′(0)=1 satisfies
  q′²=1+λq²+Aq⁴. For |A|<0.26, |q|≤1/2 gives |q′−1|<0.15,
  closing the test on the d-disc. On the boundary this gives
  1/(1.15d)≤|p|≤1/(0.85d) and |r|≥0.85/(1.15d)².
* At a turning point where p²=E, E²+λE+A=0, the half-period
  addition theorem replaces p² by E+E(2E+λ)/(p²−E) and r²
  by E(2E+λ)²p²/(p²−E)². This gives bounds there in terms
  of the same two estimates for |p| above.
* Use the harmonic argument for β with κ=2π/(3 Im(conj(a)b))
  in place of its PI value. On the pole circle
  |p²−1/s²|≤1/(2d²) by the bounds on q−s. Thus
  |ζ−1/s|≤d(1/(2d²)+1/3) by integrating the regular part.
  All expressions in the primitive argument at fixed Y are
  periodic since the two signs cancel. This proves the claimed
  bounds by the maximum principle.

To read the state at a point use p″=2p³+λp on the phase disc.
The second component is r times the root through one of
1+Y/(ur²). Rotation rescales both components back to physical
coordinates.

## Through a pole

At u*=u₀+b/2+n a+m b use σ=(−1)^(n+1), the residue of p.
Use the entrance u*+0.445 and the disc |u−u*|≤0.45.
Put q=1/v, S=−q² w, g=Y−2λσ/(3q). Then

    S²=1+λq²+(A+g/u)q⁴+2λσq³/(3u),
    q′=S+q/(3u),   g′=2λ(σS−1)/(3q²)−4A/3−g/(3u).

Take the root through σ and rationalize σS−1. This gives
regular equations across q=0. Set G=|g_entrance|+2 and
T=Re(conj(λ)u*)−1/2. For T>100, G/T<1/10, |A|<0.26,
|q|≤0.55 and |g|≤G one has |S²−1|<0.34 and
|S−σ|<0.19. In particular |q′−σ|<1/5 and |g′|<1.

Let S₀ be the root omitting both terms in 1/u and let
q₀=1/p be the limiting solution through zero. Then
|S₀−σ|<0.19 closes |q₀|<0.536 on the disc. Direct division
by the square roots gives |S₀′(q)|≤0.8 and
|S−S₀|+|q/(3u)|≤(1+G/16)/T. Every segment from the entrance
in the disc has length less than one. Thus Gronwall gives

    |q−q₀| ≤ exp(0.8)(|q−q₀|_entrance+(1+G/16)/T).

Require a bound below 0.01 to prevent a first exit in q.
The bound on g′ does the same for g. Apply the contraction
u↦u−σq(u) at u* using 5/4 times the last bound. The derivative
estimate gives injectivity on the full disc. Consequently the
pole is simple and unique there. As q′=σ at the zero, the
residue in the physical variable is exactly σ.

For the opposite sector use the solution conjugate to y at the
conjugate argument. Its spectral variable is the negative conjugate
of the original, so ray j maps to 4−j and the orientation reverses.
Its data are (−conj(s[2]),−conj(s[1]),−conj(s[3])). Reflect the
rotation index and conjugate the entire state or pole enclosure
back. This and the cubic rotations cover all six open sectors.

## Returning from the constants

The input shift is u₀+b/2. Write B=offset+J_b. Solving the
two linear equations for l,h by the Legendre relation gives

    l=−3(2J_b u₀+b B)/(4λ),   h=3(a B+2J_a u₀)/(2λ).

Thus s₃=exp(l), H=exp(h), s₁=(1−H)/s₃ and s₂=(s₁+s₃)/H.
Undo the diagonal conjugation, the sector permutation and any
reflection. This returns the full triple in the spectral gauge
and admits exactly the same choices of log lifts as the forward
map. As for PI the far physical germ uses the inverse time map
of the point actually stored by the atlas.
