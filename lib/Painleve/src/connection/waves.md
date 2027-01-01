# Two independent waves for PII(α)

This extends [the real cosine chart](oscillatory.md) to complex initial
data, a complex equation parameter, and all three rotations of the
negative axis. There are two issues with complex data. The amplitudes
need not be conjugates, and one wave can grow by a power even along
the ray. The following construction gives a posteriori tests without
assuming either wave stays small on the real axis all the way to infinity.

## The expansion and the residual

Write $q(-x)=x^{-1/4}W(t)$, $t=2x^{3/2}/3$. The equation is

$$W''+W=4W^3/(3t)-5W/(36t^2)+α\sqrt{2/(3t)}.$$

Choose P,Q independently. Put $b=2PQ$, $φ=t-b\log(3t/2)$ and start with
$P e^{iφ}+Q e^{-iφ}$. Use orders $m=0,1/2,1,\ldots$ and harmonics
$|k|≤2m+1$, $k≡2m+1\pmod2$. In the recurrence of oscillatory.md
allow these orders and subtract the source $α\sqrt{2/3}$ in the
residual at $(1/2,0)$. The zero-order resonances one level later
cancel because $b=2PQ$. For positive integer m the delayed equations
for the two unknown resonances have matrix

    [−2b−2im, −4P²]
    [−4Q², −2b+2im]

of determinant $4m^2$. No half-odd order has resonances. Products
of three rows add the three storage shifts $2m+1$ to exactly the
shift of their target row, including the factor $1/t$. When α vanishes
the half-odd rows vanish too and are omitted.

## A Volterra contour depending holomorphically on the amplitudes

Start at T positive. Follow $ζ(s)=s+b\log(s/T)$ for $s≥T$.
Let $τ=T-|b|>0$, $r=τ/T$ and $κ=|b|\log(1/r)$. Then

* $|ζ(s)|≥rs$, $|ζ'(s)|≤1+|b|/T$.
* $φ(ζ(s))=s-b\log(3T/2)-b\log(ζ(s)/s)$.
  The last term has modulus at most κ by the log series.
* For $s≥u≥T$ both $|\sin(ζ(s)-ζ(u))|$ and the corresponding
  cosine are bounded by $(s/u)^{|\Im b|}$.

For the known coefficients set
$A_m=τ^{-m}\sum_k|a_{m,k}e^{ikφ(T)}| e^{|k|κ}$, so row m is at
most $A_m(T/s)^m$. Write N for the last order and Δ for 1/2
(or 1 when α vanishes). The residual of the finite sum is bounded
by $B_0(T/s)^λ/(rs)$ with $λ=N+Δ-1$ and

$$B_0=\sum_{m>N-1}2(2m+1)M_m A_m+
\sum_{m>N-2}(M_m M_{m+1}+5/36)A_m/τ+
\tfrac43\sum_{j+k+l≥λ} A_j A_k A_l,$$

where $M_m=m+(2m+1)|b|$. These are exactly the remaining first
derivative, second derivative and cubic orders. Integrating with
either kernel replaces the factor $1/(rs)$ by

$$H=(T+|b|)/(τ(λ-|\Im b|)),$$

provided $λ>|\Im b|$. Use the weighted norm with weight $(s/T)^λ$.
With $B=HB_0$, the integral map for the correction on the ball of
radius $2B$ has Lipschitz bound
$H(4(\sum A_m+2B)^2+5/(36τ))$. Require this below 1/2.
This proves the enclosure of both W and its derivative at T.
The inhomogeneous source cancels exactly against the computed rows.

## Identifying the waves by a single spectral saddle

Use the [Flaschka–Newell system](bounds.md). First take $Q=\bar P$,
so b is real and the contour stays on the real axis. The following
calculation is a limit identifying constants. No large-parameter
approximation to those constants is used in the error bound.

Put $h=x^{-3/4}$, $μ=2λ/\sqrt x$, $F=x^{1/4}q$, $G=x^{-1/4}q'$.
The diagonal of the scaled system is
$-i((μ^2-1)/(2h^2)+F^2)σ_3$ and the off-diagonal entries are
$(μF±iG)/h-α/μ$. The two adjacent shears a,c of indices 0,1
are determined by four recessive columns, of indices −1,0,1,2.
All can be read at the right saddle μ=1. Use the three outward paths

$$μ≥1,\qquad μ=\sqrt{1+y^2/3}±iy,\quad y≥0.$$

They are level curves of the real part of the cubic phase.
At infinity their angles are $0,±π/3$. The canonical columns on
these boundaries have the same normalizations as in their adjacent
recessive sectors (the rank-two sectorial asymptotic theorem).
Use the lower curve for −1, the real path for 0 and 1, the upper
curve for 2. All paths stay to the right of the regular singularity.

Here are estimates to justify the matching. For $|μ-1|≥Rh$,
R sufficiently large, the square of the positive-frame eigenvalue is

$$-\frac{(μ^2-1)^2}{4h^4}+
\frac{F^2+G^2-2αhF+h^2α^2/μ^2-h^2 F^4}{h^2}.$$

The numerator of the correction is $2b+O(h)$ by the first row and
the derivative estimate. Thus the eigenvalue differs from the
derivative of

$$L=-i(μ^3/6-μ/2)/h^2+ib\log((μ-1)/(μ+1))$$

by $O(h/|μ^2-1|+h^2/|μ^2-1|^3)$, with integral
$O(h|\log h|+R^{-2})$ on any of these paths. Normalize each
eigenvector by its corresponding diagonal component. The other
component is its off-diagonal entry divided by the sum of the
eigenvalue and the original first diagonal entry, with the appropriate
sign. This is $O(h/|μ-1|)$, with derivative $O(h/|μ-1|^2)$
by the same separated square root (or Cauchy on discs of radius
a small constant times $|μ-1|$). Its integral of variation is $O(1/R)$.
Both $e^{±L}$ are bounded on the paths. After removing the leading
diagonal exponential, the integrated perturbation is therefore
$O(1/R+h|\log h|)$ by the exponential series for the propagator.

Set $l=(μ-1)/h$ and remove the constant diagonal factor
$D^{σ_3}$ on the left, $D=\exp(i/(3h^2))(h/2)^{ib}$.
On compact l sets the resulting equation tends to

    Y′ = [−il, U; V, il] Y,     U=2P·2^(2ib), V=2Q·2^(−2ib).

Indeed $F±iG$ tend, up to $O(h)$, to $2P e^{iφ},2Q e^{-iφ}$
and $φ=t+2b\log h$. The outer normalizations tend to
$\exp(-il^2/2)l^{ib}$ and its inverse. First let h tend to zero
at fixed R. At the ends of the three limiting segments the error
against the corresponding Weber columns is $O(1/R)$, including
the Weber asymptotic error. Transport to zero is bounded uniformly
in R because each limiting path is an anti-Stokes ray with two
bounded adjacent Weber columns of determinant one. Let R tend to
infinity. This proves convergence of the shears at μ=1. By zero
curvature those shears are constant along the deformation.

For the constants put $ν=ib$, $k=\sqrt2 e^{iπ/4}$, $j=\bar k$.
The upper component of column 0 is $k^{-ν}D_ν(kl)$, the lower
component of column 1 is $j^ν D_{-ν}(jl)$. Use $ke^{-iπ}$ for
column 2 and $je^{iπ}$ for −1. The upper component of column 1
is $-iU j^{ν+1}D_{-ν-1}(jl)/2$ by the Weber derivative recurrence.
At zero subtract column −1 from 1 and divide the upper entry by
that of column 0. Using
$D_ν(0)=2^{ν/2}\sqrtπ/Γ((1-ν)/2)$ and gamma duplication gives

$$a=-2\sqrtπ P\,e^{-πb/2+iψ}/Γ(1+ib),\qquad
c= 2\sqrtπ Q\,e^{-πb/2-iψ}/Γ(1-ib),\quad ψ=3b\log2+π/4.$$

The second formula follows by the same subtraction, or conjugating
the Weber equation. Their product is $e^{-2π b}-1$. These formulas
use no division by a wave that can vanish.

## Extension to complex waves and the other two rays

The equalities extend holomorphically from $Q=\bar P$. To see this
without a uniform bound along a real ray, keep T fixed in the log
of the contour. On any compact connected parameter neighborhood
with $|\Im b|<1/2$, start the integral equation sufficiently far
out on this same contour. There $|ζ(s)/s-1|$ becomes uniformly small,
the two leading harmonics are bounded with a constant depending on
the neighborhood, and N can first be chosen large enough to give
contraction. The truncated rows and iterated integrals are holomorphic
at fixed s, with common integrable majorants. Thus the solution,
and its Stokes data, are holomorphic there. Any successful earlier
test selects the same tail: subtract the two solutions on the common
end in the weaker decay norm, where the smaller successful Lipschitz
test still applies to their difference. The homogeneous oscillator
has no nonzero solution decaying faster than $s^{-|\Im b|}$.
Continue along paths to the real slice (scaling both amplitudes to
zero stays in the strip). The identity theorem on a totally real
slice gives the displayed equalities throughout. This also shows
why the logarithmic contour can depend on the evaluation point.

Take $b=-\log(1+ac)/(2π)$ on the principal branch, and solve
the two displayed linear equations for P,Q. The remaining multiplier
is fixed by the cubic since $1+ac≠0$. For $2α\notin\mathbb Z$
these data identify the solution uniquely. The ratio of canonical
fundamental matrices has no jumps and tends to I at infinity. At zero
the two nonresonant Frobenius connection matrices conjugate the same
monodromy to the same diagonal, so their quotient commutes with the
exponent and the singularity is removable. Apply Liouville. For α=0
the point is ordinary. At other resonances this argument constructs
a preimage without claiming uniqueness.

Finally $\tilde q(z)=ωq(ωz)$ for $ω=e^{2πi m/3}$ has the same
equation. Replacing λ by $λ/ω$ in the spectral system shifts ray
indices by $-2m$. Undo the rotation for both the value and derivative.
These charts give three rays and their local continuations. They do
not assert a pole-free sector of fixed positive opening.

## Off-axis reads

For complex T with $S=\Re T>0$, start at s=S and use
$ζ(s)=s+i\Im T+b\log(s/S)$. Replace T by S in the real
weights, keeping $φ(T)$ and the evaluation point unchanged.
The ratio $ζ(s)S/(sT)$ differs from one by at most
$δ=(|\Im T|+|b|)/|T|$. Require $δ<1$ and use
$κ=-|b|\log(1-δ)$. The kernel estimate is unchanged. For the
identification of the data, the bounded imaginary translation can
be viewed as a complex translation parameter in the contour.
On compact translation sets the same sufficiently distant starting
point gives uniform convergence and holomorphic dependence.
Continue the identity from real translations. A fixed positive
angular aperture is still subject to the residual test, since
one of the two exponentials can be very large.

## Consistency when the evaluation point moves

This is useful also for III, IV and V where one need not know a
closed spectral formula. Two choices of positive start T in
$ζ(s)=s+b\log(s/T)$ give contours differing by a constant.
For large s the truncated approximation is bounded uniformly in
the whole connecting strip, since the phase changes by a bounded
amount. On any fixed-width tube around this approximation the
oscillator right sides and their first derivatives are uniformly
bounded there. For the rational equations the small denominators
in the wave computations tend uniformly to one.

Transport the exact solution and the approximate one to the
adjacent contour along the straight segment of bounded length.
Gronwall for the difference, including the integrated residual,
keeps the error $O(s^{-λ})$ there, by a first-exit argument on
the tube. The transported solution satisfies the integral equation
on the common end: the free boundary term tends to zero because
$λ>|\Im b|$. Use the slower of the two allowed decay rates and
the smaller-order successful Lipschitz bound on this end (the
approximations differ only in higher rows). In this last argument
the two contours can first be joined in arbitrarily short steps:
the strict contraction inequalities persist locally under a small
translation. Equivalently compare at higher common order sufficiently
far out, which gives contraction uniformly throughout a compact set
of translations. This proves equality by uniqueness on the common
end and ordinary analytic continuation back to either starting point.

The implementation of the translated estimate is shared by
I through V. For III and V the input t is the scaled complex
coordinate $ωz$. For IV it is $z^2/\sqrt3$ near the negative ray.
For all five equations the independently supplied contact point
can be off the central ray. The condition $\Re t>0$ specifies
the local root, with the additional residual and normal form
tests still required.

## Reaching infinity with two genuinely complex amplitudes

The first contraction test can fail eventually on a straight ray.
For example, when Im b>0 the positive harmonic grows like a power
of the radius and its absolute square enters the Lipschitz bound.
Increasing the order with the radius is unnecessary.

Here is a second enclosure for all five oscillators. Write
φ(t)=t−b log(ct), where c is the positive normalization constant,
S=Re T>|b|, and start at

    U = S + i (Im b) log(cS).

Use the translated Volterra contour at U. The modulus of either
leading exponential there is bounded independently of S, since
φ(U)=S−(Re b) log(cS)−b log(U/S). Moving the height to a computed
midpoint is allowed. Only the bound tested there is used.

Next consider the vertical segment from U to T. There |t|≥S and
d Im φ/d Im t = Re(1−b/t)>0. Evaluate the same finite rows at T.
For all row norms and the residual use τ=S, and replace the bound
on each harmonic by the larger of its two endpoint moduli.
This proves an absolute residual bound R everywhere on the segment
by the same cancellations as on the Volterra contour. For I, II
and IV take R=B₀/S. For III and V divide this by the lower bound
D for the rational denominator on the tube below.

Let M be one plus the largest approximate state component norm
on this segment, including the derivative in the second-order
oscillators. Use the unit tube and the sup vector norm. The free
oscillator has matrix norm one. The remaining Lipschitz bounds L are

* I: 2√(6/(5S)) M + 9/(100S²),
* II: 4M²/S + 5/(36S²),
* IV: 2c₄ M/√S, where c₄=3^(3/4)/2.

For III and V bound the numerator in the polynomial identities
of [III](piii_waves.md) and [V](pv_waves.md) by Y obtained
by taking absolute coefficients, replacing both W,V by M and
ε by s=1/√S. Every monomial has state degree at most five,
so the row sum of the derivative is bounded by 5Y/M. For III
take D=1−sM, J=s. For V take D=1−s²M², J=2s²M.
Require D>0. The quotient rule gives L=Y(5/(MD)+J/D²).

If the initial enclosure at U has truncation error e and
d=|Im(T−U)|, require

    E = (e+d R) exp(d(1+L)) < 1.

Gronwall up to the first exit proves there is no exit, and gives
E as an absolute error in each component at T. Only the analytic
truncation error at U is propagated. The leading polynomials are
reevaluated at T with outward rounding. This avoids amplifying
a rounded starting value, particularly on very long segments.
The public state functions use this test if the direct test fails,
or unconditionally with `balance=true`.

### Why one fixed expansion suffices on an unbounded region

Fix a compact family in the open wave strip and a number μ<1/2.
Consider T with S tending to infinity and
|Im T−(Im b) log(cS)| ≤ μ log S + O(1). This includes the straight
ray for μ≥|Im b|. At U the leading harmonics stay bounded, the
translated distortion tends to zero, and every higher row tends to
zero. Choose order first, large enough to dominate the limiting
Lipschitz constant by the decay exponent. Then the initial
contraction succeeds for all sufficiently large S. For fixed
order its truncation error is O(S^−λ). On the segment a term
of order m has harmonics of degree at most 2m+1, so its bound is
O(S^μ S^(−m(1−2μ))). This holds for the residual monomials as
well by the row shifts, starting at m=λ+1. Thus M=O(S^μ), L=o(1)
by a power and d≤μ log S+O(1). Gronwall costs O(S^μ), while R
decays to any prescribed algebraic order by choosing λ large
enough. This proves eventual success with one fixed order in
exact arithmetic. A working precision still has to resolve the
phase and the input parameters. The argument does not cover the
elliptic interior at a fixed angle between two generic wave rays.

## The maker

`WaveTail(e,data)` prepares the two sets of amplitudes and the
Fourier rows for one marked end. It accepts spectral data or the
result of the corresponding wave inverse. The physical query uses
the same marking, frequency and branch as that inverse. For III
and V keep the lift used to measure the amplitudes in the sheet
assignment. For the conditional inverses the input accuracy retains
the hypotheses of the finite atlas.

`makechart(m,ODE(e),z;tol,germ_tol)` requires a successful read at
the anchor z. Membership of the read region tests the value bound.
The germ region also tests the physical derivative. The exterior
coordinate measures depth by |anchor/z|. A finite atlas can receive
this chart by ordinary gluing. The anchor need not be the point of
minimum radius. In particular the tests can accept complex points
on either side of the ray. No pole is in the accepted region because
the bounded residual and all division tests must pass.
