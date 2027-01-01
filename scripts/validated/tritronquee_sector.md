# From the positive ray to the whole tritronquée sector

The sign is $u''=6u^2-z$. Assume exactly the hypotheses of
$\,\texttt{Tritronquee}\,$ in Lean. Then for
$|\arg z|<4\pi/5$ and $|z|\ge4$ the solution is regular and
$|u(z)|\le 4(1+|z|)$. This is a paper proof. The Lean reduction in
[TritronqueeSector.lean](../../lean/PadeTaylor/Validated/TritronqueeSector.lean)
takes such a bound even just at regular points. The compact part uses
a separate exact integer check below. The [Lean proof](tritronquee_transport.md)
uses a shorter route for the exterior. It transports the given meromorphic
solution after a single algebraic subtraction. The two auxiliary small
solutions constructed here are unnecessary for that proof.

[Costin, Huang and Tanveer](https://arxiv.org/abs/1209.1009) proved the
full conjecture. The argument here is arranged for a certificate from the
weaker ray data. It avoids computing the Stokes constant. The important
point is to control the two modes differently on a horizontal line, then
descend just four units to the lip of the cut.

## Two small solutions

Take principal powers and set
\[
 t=\tfrac45 24^{1/4}z^{5/4},\qquad
 u=-\sqrt{z/6}(1+H(t)/\sqrt t).
\]
The sector becomes the cut plane. Since $(dt/dz)^2=2\sqrt{6z}$,
substitution gives
\[
 H''+H=a t^{-3/2}-bH/t^2-g H^2,\quad
 a=4/25,\quad b=9/100,\quad g=1/(2\sqrt t).
\]
Write $L=a t^{-3/2}$. The forcing for $(H-L)''+(H-L)$ is
$G(H)=-3t^{-7/2}/5-bH/t^2-gH^2$. All decimals below stand for
rationals. On the right half-plane with $r=|t|\ge4$ use
\[
 H(t)=L(t)+\int_0^\infty \sin s\,G(H)(t+s)\,ds.
\]
Use the same formula with $t-s$ for a second solution $F$ on the
upper left quadrant, also for $r\ge4$. For either sign,
\[
 \int_0^\infty |t\pm s|^{-7/2}\,ds
 \le r^{-5/2}\int_0^\infty(1+v^2)^{-3/2}\,dv=r^{-5/2}.
\]
In the ball $\sup r^{3/2}|H|\le .36$, the forcing is at most
$(.6+.09\cdot .36+.36^2/2)r^{-7/2}<.7r^{-7/2}$.
The map takes this ball into itself ($.16+.7/4<.36$) with Lipschitz
constant at most $(.09+.36)/4$. Uniform convergence on compact sets
gives analytic solutions, continuous up to the included edges.
Differentiation by moving the endpoint of the horizontal integral
replaces sine by signed cosine. This follows by deforming the path,
since the closing segment at infinity contributes zero. Thus both
$|H-L|$ and $|H'-L'|$ are at most $.7r^{-5/2}$, and likewise for $F$.
The equation continues the solutions locally across finite edges away
from zero (on the chosen branch).

On the positive ray the given solution has $H=O(t^{-3/2})$ and
$H'=O(t^{-5/2})$ by the two ray hypotheses. Variation of constants
with the endpoint sent to infinity gives the same integral formula.
Even with its unknown big-O constant, the integral is $O(t^{-5/2})$.
Thus the solution belongs to the contraction ball sufficiently far
out. Uniqueness there and the meromorphic identity theorem identify it
with the right solution. This is the step from one ray to a sector.
Reality gives reflection, so only the upper left quadrant remains.

## Crossing to the left without losing the exponential

For $t=x+iy$, $x\le0$, $y\ge4$, put
\[
 D=H-F,\quad V=b/t^2+2gF,\quad N=VD+gD^2,\quad
 p=(D-iD')/2,\quad m=(D+iD')/2 .
\]
Then $|V|\le .45/r^2$ and
\[
 p'=ip+iN/2,\qquad m'=-im-iN/2.
\]
At $x=0$, $|p|,|m|\le1.4 y^{-5/2}$ and also $|D|\le1.4y^{-5/2}$
by direct subtraction. At $y\to\infty$ they vanish uniformly for
$x$ in any fixed finite negative interval. Indeed along a horizontal
line the linear flow preserves the sum norm of the two modes.
While that sum is at most 1 its growth rate is at most
$(.45/y^2+1/(2\sqrt y))$ times the sum. Gronwall on the fixed interval
gives the assertion and excludes a pole there for large $y$.

Bootstrap $|p|,|D|\le .1$ on a strip $-X\le x\le0,\ y\ge4$.
Every estimate below is independent of $X$. We have
\[
 |N|\le .010625/\sqrt r,\qquad |m|\le .00532/\sqrt r .
\]
For the latter integrate $\partial_y m=m+N/2$ backwards from infinity,
using the kernel $\exp(y-s)$ for $s\ge y$. The norm $r$ only increases.
A horizontal integral of $N$ itself would now diverge with $X$.
Remove the quadratic forcing in the incoming mode first. Set
\[
 R=N-gp^2=VD+g(2pm+m^2),\qquad n=m+gp^2/6 .
\]
Then
\[
 |R|\le .045/r^2+.00054/r,\qquad
 n'+in=-iR/2+g'p^2/6+i gpN/6 .
\]
The same vertical integral gives $|n|\le .0063/r$, since
$.0225/4+.00027+.01/48+.1\cdot .010625/12<.0063$.

Now use $P=p-gp^2/2+g^2p^3/3$. Substitution cancels both
nonintegrable powers in the outgoing mode.
\[
 P'-iP=iVD/2+i gpn+i gm^2/2-g'p^2/2
          -i gpR/2+2gg'p^3/3+i g^2p^2N/2 .
\]
Thus $|P-p|\le .0013$ and
$|P'-iP|\le .023/r^2+.002/r^{3/2}$. For the latter the coefficient
of $r^{-2}$ is at most $.0225+.001/12$. The other coefficient is at most
\[
 .05\cdot .0063+.00532^2/4+.01/8+
 .025(.045/4+.00054)+.01\cdot .010625/8 < .002 .
\]
Integrate along $y=4$ from $x=0$. The two integrals of powers are at
most $\pi/8<.4$ and $1.5$ respectively, the latter by splitting at
$|x|=4$. Hence
\[
 |p(x+4i)|\le1.4/32+2(.0013)+.023(.4)+.002(1.5)<.059 .
\]
Transporting $p$ **upwards** with $\partial_y p=-p-N/2$ now gives
$|p|\le.059+.00266$ everywhere in the strip and $|D|\le.059+2(.00266)$.
Both improve the bootstrap strictly. The high-$y$ observation makes
the first-exit argument compact on every bounded $x$ interval.
A pole cannot be a first exit with $D$ bounded since $F$ is regular.
This proves the estimates for every $X$.

## Down to the cut

For $x\le-6$ descend from $y=4$ a distance $0\le s<4$.
With $M=|p|+|m|$ we have $M(0)<.062$ and the upper derivative satisfies
\[
 M'\le A M+B M^2,\qquad A=1+.45/36,\quad B=1/(2\sqrt6).
\]
Indeed the two inhomogeneous contributions sum to at most $|N|$.
The comparison solution is
$.062 e^{As}/(1-.062 B(e^{As}-1)/A)<14$ since $e^{4.05}<58$.
Its denominator stays positive. Thus $H$ remains bounded down to
the lip. For $r\ge8$ the pieces just proved exhaust the upper half
of the cut plane, since $|x|<6$ and $y<4$ imply $r^2<52$.
There $|H|\le15$, which gives the claimed growth bound on returning
to $|z|\ge4$. In particular no algebraic asymptotic estimate uniform
up to a Stokes ray has been assumed.


## Closing the compact part with integers

Run `scripts/cap julia scripts/validated/tritronquee_sector.jl`.
The inputs are the two integers in the conclusion of the Lean proof
`RealRow.origin`, each with an absolute error of $10^{-50}$ after
division by $10^{50}$. This calculation uses no spectral data and no
floating-point steps in the checks. The printed ratios alone are rounded.

By reflection take $y=\Im z\ge0$. If $\Re z=x<0$ in the sector,
$y\ge(-x)\tan(\pi/5)\ge-.7x$ since $\tan^2(\pi/5)=5-2\sqrt5>.49$.
Round $(4x,4y)$ to the nearest integers $(i,j)$. Then
$7i+10j\ge-9$ and $i^2+j^2\le(16+1/\sqrt2)^2<280$.
The 375 centres with $j\ge0$, $7i+10j\ge-9$, $i^2+j^2\le280$,
on the quarter-unit lattice, are covered by the check. The closed discs of radius $1/4$ cover the desired set,
including the seam. The parent of a centre goes one lattice step
towards the imaginary axis or, on that axis, towards zero. Every parent
still meets both integer inequalities.

At centre $c=(i+\mathrm i j)/4$, put $w=4(z-c)$ and use
$P=\sum_{k=0}^{80} p_k w^k/10^{60}$ with Gaussian integer coefficients.
The constant and linear terms are the value and the derivative in $w$
of the parent polynomial at the corresponding unit step. At the root
they are the given approximations to $u(0)$ and $u'(0)/4$. After
solving for each successive coefficient by nearest integer rounding,
the script checks **all** the coefficients of
\[
 16P''-6P^2+c+w/4
\]
through degree 160 by integer convolution. The sums of absolute real and
imaginary parts bound $|P|$ by 3 and the residual by $10^{-39}$ throughout
$|w|\le1$. The measured maxima are 2.123 and $5.097\cdot10^{-45}$
rounded upwards.

Along a unit-speed radial segment in $z$ let
$E=\max(|u-P|,|u'-4P'|/8)$. While $E\le1$ the first error has upper
derivative at most $8E$ and the second at most
$(6(2\cdot3+1)E+10^{-39})/8$. Thus over length $1/4$,
$E_{\rm out}\le 8(E_{\rm in}+10^{-39})$ by Gronwall and $e^2<8$.
Even 23 parent steps and a final full disc give less than $10^{-17}$.
The strict improvement closes the bootstrap. Boundedness excludes a
pole at a first stopped point, including an endpoint of a segment.
This proves regularity throughout the compact part conditional only on
the checked integer computations and the origin enclosure.

### Kernel certificate

Run `scripts/validated/prove-tritronquee` to check `compactSector`
directly from the positive-ray hypothesis. For the packed polynomial
checks we take degree 80 with the same denominator. Julia supplies the
coefficients of both $P$ and $Q$. Lean checks $4P'=Q$ exactly, bounds the
size and full residual on the closed unit disc, and verifies both components
of every transfer using Gaussian integer Horner evaluation. It also checks
the coverage inequalities and the Gronwall argument above. Conjugating
the **trial polynomials** gives the southern discs, starting from the same
two real origin approximations. This requires no symmetry theorem about
the unknown solution. The generated proof reports only `propext`,
`Classical.choice` and `Quot.sound` as axioms.
