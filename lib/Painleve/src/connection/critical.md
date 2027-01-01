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

## Spirals and the boundary of the Jimbo strip

Call the two exponents p,q, so q=1−ρ and p=ρ (p=1+ρ in III).
Positive real parts are sufficient but stronger than needed.
Choose a unit complex number d such that

    μ ≤ min(Re(dp),Re(dq)),   μ>0.

Then |ip+jq|≥μ(i+j) for all nonnegative integer indices i,j,
and the proof above goes through unchanged. In particular use the
conjugate of the normalized bisector p/|p|+q/|q|. This works whenever
the two nonzero exponents do not point in opposite directions.
When one exponent is purely imaginary the approach log t=−dR
shrinks both variables as R tends to infinity. The lift matters,
and the smallness tests on the actual two variables remain necessary.

For VI take a nonintegral σ with Re σ=0 or 1. Away from the zeros
and poles of the matching factors the Jimbo coefficient is the
holomorphic continuation from the open strip. To justify this
locally, fix a separating direction d at the given exponent. It
works throughout a small complex parameter neighbourhood. Go
sufficiently far on the same spiral to have a common bidisc
with a strict tail estimate. Both the coefficient recursion and
its normally convergent sum then depend holomorphically on the
parameters. The equality of the resulting character with the
input, valid in the open strip, extends to the boundary by the
identity theorem. Use a single local logarithm for the chosen
eigenvalue. This argument excludes integral resonances and does
not assert radial convergence on the principal sheet.

For the comparison in connection_oblique.jl use Picard's solution
with periods 1 and τ, argument a+bτ and the usual normalization
by the two half-period values. The first term of the Fourier
expansion of ℘ gives −4 exp(2πia) (t/16)^(2b), since the elliptic
nome is t/16+O(t²). Thus b=ρ/2 and exp(2πia)=−A 16^ρ/4.
Turning t adds twice the number of turns to τ. The numerical
oracle uses ℘ itself at the lifted argument, including all powers.

## From the spiral back to a physical bank

`critical_angular_state` continues on log t from a winding number
where the power series contracts. In one step write s=Δ log t,
X=X₀ exp(ps+f), Y=Y₀ exp(qs−f), f(0)=0, f′=V, V′=G with
the same p,q,G as above. In III use X=t times the physical
dependent variable throughout. For a proposed step h use radius
r=5|h|. Choose b>0 and put a=r(|V₀|+b). Enclose G on

    |s|≤r,   |f|≤a,   |V−V₀|≤b

by complex ball arithmetic, including the exponential arguments
ps+f and qs−f. Require analytic denominators and r sup|G|<b.
The Picard iterates stay in this tube by integration along radii.
The Lipschitz bound on this compact tube gives convergence by
the usual factorial estimate. For the two Taylor series f,V−V₀
the remainders after degree N are at most a/(4·5^N), b/(4·5^N)
by Cauchy. The coefficients are generated by polynomial products,
using X′=(p+V)X, Y′=(q−V)Y and coefficient division for every
reciprocal. Evaluate f first and recover X and Y multiplicatively.
This keeps the errors relative even on a bank where a power is
tiny. The dyadic step fractions sum to the requested winding
exactly. Only the initial power chart and these analytic tubes
enter the proof. A passage through a singular coordinate can fail
the tube test even at a regular point of the solution.

For III and V an independent angular check uses the limiting
first integral on both boundary lines. Let ℓ=log t and write
a dot for d/dℓ. At ρ=1+λ set v=q/t in III or (q−1)/t in V.
Deleting positive powers of t gives

    v v̈−v̇²=b v+d,    (b,d)=(β,δ) or (γ,2δ).

Thus v=A exp(λℓ)+B+C exp(−λℓ), B=b/λ²,
4AC=B²+d/λ². At the lower edge of III invert q and replace
(b,d) by (−α,−γ). At the lower edge of V put v=1/(q−1)
and ρ=−λ. Dividing the limiting equation for v̇² by v(v+1)
and integrating with respect to v gives

    v̇²=λ²v(v+1)+2α(v+1)+2βv.

The same three terms work with B=−(λ²+2α+2β)/(2λ²) and
4AC=B²−2α/λ². The example compares the finite reads with
these explicit waves at t=10⁻⁸⁰. The bounds on the differences
come directly from the two ball evaluations and do not assume
a numerical size for the deleted terms.
