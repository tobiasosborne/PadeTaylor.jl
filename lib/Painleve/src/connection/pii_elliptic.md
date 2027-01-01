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
