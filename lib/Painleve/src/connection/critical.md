# A two-power chart at a fixed singularity

The generic small-t chart does not need a convergence conjecture for a
conformal-block sum. Expand the **solution** in the independent variables
x=A t^ρ and y=t^(1−ρ)/A on the chosen lift of log t, with A nonzero
and 0<Re ρ<1. Set X=x exp F, Y=y exp(−F), D=t d/dt, V=DF, w=ρ+V.
The solution q is X for III and VI and 1+X for V. Substitution gives
$DV=G(X,Y,w)$ as follows, with t=XY=xy.

    III   α t X + β Y + γ t² X² + δ Y²

    V     X w²/(2q) + X(αq+β/q) + γY q + δ Y² q(q+1)

    VI    [X/(X−1)+Y/(1−Y)] w²/2 − [t/(t−1)+Y/(1−Y)] w
          + (X−1)(1−Y)/(t−1)² [
              αX + βY + γX(t−1)/(X−1)² + δY(t−1)/(1−Y)² ].

This also gives the recurrence. At degree n, X and Y are known from
lower degrees using DX=X(ρ+V), DY=Y(1−ρ−V). Divide each nonlinear
coefficient by iρ+j(1−ρ)−ρ (respectively −(1−ρ) in place of −ρ).
The support i≥1 (respectively j≥1) makes this safe beyond degree one.
Then V is obtained by dividing G by iρ+j(1−ρ). No V of degree n can
enter G at degree n. This triangularity also holds for the geometric
recurrences for the three denominators. Degree here counts x and y
equally. Evaluating the monomials as we go makes a sheet change just
a change of the two first coefficients. In particular rational ρ
requires no collision handling.

## An a priori tail

Use the Banach algebra of absolutely summable coefficients on the
bidisc of radii s|x|, s|y| for a scale s>1. On series with zero constant,
D⁻¹ has norm ≤1/μ for 0<μ≤min(Re ρ,1−Re ρ). Use the norm
max(‖F‖, ‖V‖/μ). In its unit ball one has

    ‖X‖ ≤ e s|x| = a,    ‖Y‖ ≤ e s|y| = b,    ‖t‖ ≤ s²|xy|,
    ‖w‖ ≤ |ρ|+μ.

Bound G by substitution, replacing sums by sums of magnitudes and
each geometric inverse by 1/(1−norm of its nonconstant term).
Require the latter norms <1. If this bound B is below μ²/4, the map
(F,V) ↦ (D⁻²G,D⁻¹G) maps the unit ball into the ball of radius 1/4.
It is analytic there. Cauchy on complex lines of radius 1/2 gives
Lipschitz constant ≤1/2 throughout the ball of radius 1/2. Hence a unique
fixed point in this ball. Zero constants are preserved because every
term of G contains a small variable. Every coefficient is forced by
the triangular recurrence. After total degree N the absolute remainders
for X and V at the requested point are bounded by a/s^(N+1) and
μ/(4s^(N+1)). This controls q and tq′=X(ρ+V) by ball arithmetic.

This is a sufficient domain. It excludes logarithmic and oscillatory
boundary exponents. It proves convergence and tails of these three
local solution series. Convergence of a particular representation
of τ as a sum over partitions is a separate question.

## The full open strip for III

For III use the smaller monomial $x=A t^{1+ρ}$ from the outset,
leaving $y=t^{1-ρ}/A$ unchanged. Then $X=tq$, $Y=t/q$,
$G=αX+βY+γX^2+δY^2$. Replace ρ by $1+ρ$ **only** in the x
weights of the recurrence and the majorant, keeping $w=ρ+V$.
Now μ can be any positive lower bound for $1-|\Re ρ|$ and the
same proof covers $-1<\Re ρ<1$. The last step divides the X ball
by t. The strip estimate in bridge.md uses the same altered x
weight. In particular a negative real part needs no reciprocal
change of Lax gauge.
