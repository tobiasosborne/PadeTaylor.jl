# Direct transport in Boutroux time

This is a variant of the [sector argument](tritronquee_sector.md) for
formalisation. Since the hypothesis gives a meromorphic solution, one
can transport that solution itself. A single algebraic subtraction
suffices on both banks. There is no auxiliary nonlinear integral equation
to solve. The estimates below describe the argument, with the current
extent of the Lean proof tracked under V7 in [PLAN.md](../../PLAN.md).

Write $t=x+s y$ with $s=\pm i$, $y\ge0$, excluding the nonpositive
real axis. Put $U=\sqrt t$, $q=|U|$, $r=q^2$, $R=a t^{2/5}$ with
$a>0$, $a^5=25/6912$, and $Z=6R^2$. The sector maps to the slit plane
by the inverse $t=(z/(6a^2))^{5/4}$, and $|z|>4$ gives $r>10$.
The transformation and equation are
\[
 D=-U(1+u(Z)/R)-4/(25U^3),\quad J=D',\quad J'=-D-N,\quad
 N=V+gD^2,\quad V=D/(4U^4)+392/(625 U^7),\quad g=1/(2U).
\]
Use $E=\max(|D|,|J|)$ and $p=(D-sJ)/2$, $m=(D+sJ)/2$.
Then $p'=sp+sN/2$, $m'=-sm-sN/2$ and $|p|,|m|\le E\le |p|+|m|$.
A continuous bound on $E$ makes the set of regular points satisfying
the bound closed on every compact subinterval of a path. Indeed it bounds
$|u(Z)|$ locally, whereas a pole forces this norm to diverge. Thus a
strictly improved estimate on every stopped subinterval propagates.

## From the right

The ray hypothesis gives $E=O(q^{-3})$ on the positive real axis by
$R^5=25q^4/6912$ there. For each fixed $y$ this estimate persists on
the vertical segment of length $y$ as $x\to+\infty$, with a constant
depending on $y$. Use $E'\le E+|N|$ in the upper derivative sense
and stop at $E=1$. The source is then at most $E+q^{-7}$, and $q$
is bounded below by $\sqrt{x}$ throughout. This gives
$|N|=O_y(q^{-7})$ on each such horizontal line. Multiplying the modes
by their oscillatory integrating factors and taking the initial point
to $+\infty$ gives $E=O_y(q^{-5})$ there.

Now propagate $E\le0.2/q^3$ from the right as long as $x\ge0$ and
$r\ge4$. This gives $|N|\le0.6972/q^7$. With $w=-x$ increasing, the
derivative of $A/((r-w)q^3)$ is
$A(1-3w/(2r))/((1-w/r)q^7)\ge A/q^7$.
Apply this with $A=0.35$ to each mode. The terminal term at infinity
vanishes, so both modes are bounded by $0.35/q^5$. Hence
$E\le0.175/q^3$, as required.

## Across the left

On $w=-x\ge0$, $y\ge4$, propagate $E\le0.1$ simultaneously for all
$y$. Under this assumption $|N|\le0.018/q$. Going down the vertical
line from infinity, the multiplier of $m$ decays exponentially and
$q$ decreases, so $|m|\le0.009/q$. Put $L=N-gp^2$ and correct both
modes by
\[
 n=m+gp^2/6,\qquad P=p-gp^2/2+g^2p^3/3 .
\]
Then $|L|\le0.025/q^4+0.6272/q^7+0.00093/q^2$ by expanding
$D^2-p^2=2pm+m^2$. The exact identities are
\[
 n'+sn=-sL/2+g'p^2/6+sgpN/6 ,
\]
\[
 P'-sP=sV/2+sgpn+sgm^2/2-g'p^2/2-sgpL/2+
             2gg'p^3/3+sg^2p^2N/2 .
\]
Use $|g'|=1/(4q^3)$ and $q\ge2$ in the first equation. Its right side
times $q^2$ is at most
$0.025/8+0.6272/64+0.00093/2+0.01/48+0.1\cdot0.018/12<0.0145$.
Integrating down gives $|n|\le0.0145/q^2$. In the second equation the
right side times $q^3$ is bounded by
\[
 0.0125/2+0.3136/16+0.05\cdot0.0145+0.009^2/4+0.01/8
 +0.025(0.025/4+0.6272/32+0.00093)+0.001/24+0.01\cdot0.018/8 <0.029.
\]
At fixed $y$, $-0.085/\sqrt{r+w}$ has derivative
$0.085/(2r\sqrt{r+w})\ge0.029/q^3$, so the horizontal increment in
$|P|$ is at most $0.0425$. At $w=0$, $|p|\le0.35/32<0.0125$.
Since $|P-p|\le0.0013$, this gives $E\le0.0125+0.0026+0.0425+
0.0045<0.063$. This improvement is uniform in $y$. To extend the strip
another fixed distance, use $|E'|\le E+|N|\le1$ wherever $E\le0.1$.
Thus the unbounded height creates no compactness assumption.

## The final four units

Where $x<0$, $0<y<4$ and $r>10$, one has $|x|>8$. Descend from
$y=4$ and write $w=4-y$. Along this segment $q\ge2.8$. The barrier
\[
 B(w)=\frac{0.064 e^{1.01w}}{1.012-0.012e^{1.01w}}-0.001
\]
starts at $0.063$, stays below 14 and has derivative
$1.01(B+0.001)(1+3(B+0.001)/16)$, strictly above
$B+B/(4q^4)+B^2/(2q)+0.6272/q^7$. This proves regularity throughout
the exterior. The compact certificate includes the seam.

## Lean proof map

All the following declarations live in
[`PadeTaylor.Validated.Tritronquee.Boutroux`](../../lean/PadeTaylor/Validated/TritronqueeBoutroux.lean).

| Step | Declaration |
|---|---|
| Equations of motion | [dD and dJ](../../lean/PadeTaylor/Validated/TritronqueeBoutroux.lean), [dp and dm](../../lean/PadeTaylor/Validated/TritronqueeOscillators.lean) |
| Meromorphic continuation and scalar comparison | [safe_closed, advance and fence](../../lean/PadeTaylor/Validated/TritronqueeAdvance.lean) |
| Terminal terms and horizontal majorants | [incoming_bound and horizontal_limit](../../lean/PadeTaylor/Validated/TritronqueeIntegrating.lean), [east_bounds and west_bound](../../lean/PadeTaylor/Validated/TritronqueePrimitives.lean) |
| Tail on each horizontal line | [axis_weak](../../lean/PadeTaylor/Validated/TritronqueeExterior.lean), [weak_of_axis](../../lean/PadeTaylor/Validated/TritronqueeLift.lean) |
| Uniform estimate on the right | [sharpen and right_of_weak](../../lean/PadeTaylor/Validated/TritronqueeRight.lean) |
| Corrected residuals and uniform extension to the left | [Gn_le and GP_le](../../lean/PadeTaylor/Validated/TritronqueeCorrected.lean), [left_of_right](../../lean/PadeTaylor/Validated/TritronqueeLeft.lean) |
| Descent and inversion | [descent](../../lean/PadeTaylor/Validated/TritronqueeDescent.lean), [preimage and reach_safe](../../lean/PadeTaylor/Validated/TritronqueeDirections.lean) |
| Assembly with the compact sector | [sector_of_compact](../../lean/PadeTaylor/Validated/TritronqueeExterior.lean) |

For a direct growth estimate, $r>10$ gives $q>3$. The bound $E\le14$
in the whole exterior implies
$|u(Z)|\le |R|(1+(14+4/(25q^3))/q)\le6|R|\le4(1+|Z|)$,
formalised separately as
[exterior_bound](../../lean/PadeTaylor/Validated/TritronqueeExterior.lean).
