# Reading a Stokes multiplier from two decaying solutions

Use the exterior variable $x=1/λ$. In each ramified or unramified coordinate
the two by two traceless system has the form

    Y′ = λ^(r−1) C(x)/D(x) Y,    D(0)=1,   C(0)=diag(a,−a),   a ≠ 0.

Primes here are λ derivatives. Take the two phases ±φ, with
φ′ = λ^(r−1) b(x), b of degree at most r, including the logarithmic
derivative. Fix log λ on the *lifted* ray. The normalization is H(0)=I in
Y = H exp(φ σ₃). The quantity we need small is the **polynomial**

    E = C H − D H b σ₃ + x^(r+1) D H_x.

Only orders 0 through r have to vanish exactly. Solve these equations
with H₁,…,Hᵣ off-diagonal. At order k the diagonal fixes bₖ (the second
diagonal follows by taking the trace after left multiplication by the
formal inverse, since tr C=0). The off-diagonal divides by ±2a.
Call this polynomial F.

For higher accuracy extend each column h of F. At k>r, set its k-th
off-diagonal coefficient from the off-diagonal equation. Its diagonal
defect e at k determines the previously free diagonal coefficient at
n=k−r. Add c xⁿ times the corresponding column of F to h. By the product
rule this adds just n c in the diagonal at k and nothing below it, so
c=−e/n. Only F needs to be enclosed. Round all the higher corrections as
desired, **then form E again**, dropping only the known zeros through r.
This also avoids interval growth from a long triangular recurrence.

## An exterior error theorem

On a ray λ=ρ w, |w|=1, ρ≥R, choose j with
Re d(φⱼ−φ₃₋ⱼ)/dρ ≤ 0. Check by dominance of the leading real part over
the sum of the moduli of the lower terms at R. Write |P|ᵣ for the sum of
entrywise moduli of the coefficients weighted by R⁻ᵏ, an upper bound on
both row and column norms. Put

    d = 1 − |D−1|ᵣ > 0,       h = |H|ᵣ,
    e = Σ_{k>r} |Eₖ| R^(r−k) / ((k−r)d).

Thus the integral along the whole ray of the norm of
L = λ^(r−1) E/D is at most e. Even a large h is allowed. Indeed
H′ = A H − H φ′σ₃ − L implies (det H)′ = −tr(adj H L), by the
polynomial determinant identity. Hence |det H−1| ≤ h e. Require h e < 1.
Then the integral of the norm of H⁻¹ L is at most m=h e/(1−h e).

Write the decaying column as exp(φⱼ) H v. Its equation has diagonal
part diag(φₖ′−φⱼ′) and perturbation H⁻¹ L. Inward propagation by the
diagonal part has norm at most one. Integrate the perturbation from
infinity with free term the j-th unit vector. The n-fold integral has
norm at most mⁿ/n! by ordered integration. This proves existence,
uniqueness among solutions with this normalization (iterate the
homogeneous equation for the difference), and the absolute error at R

    ‖Yⱼ − exp(φⱼ) H eⱼ‖∞ ≤ |exp(φⱼ)| h (exp(m)−1).

Shrinking the ray to its endpoint uses no unstable outward integration.
The same proof holds on every tail, so this is a chart to infinity.
An adjacent pair of recessive columns gives a canonical basis. Express
the next column in that basis by determinants. Continue around any
intervening finite singularities on the specified side, keeping the
lifts of the rays. The coefficient of the middle column is the multiplier.

## From the ray to a common point

On a finite step λ=c+ℓt, 0≤t≤1, write D(t)Y_t=N(t)Y, clearing
denominators again. Form the Taylor polynomial P of the transfer from I
by coefficient comparison. Now d=|D₀|−Σ_{k>0}|Dₖ| must be positive.
The variation of constants formula and Grönwall give the transfer error

    exp(Σ ‖Nₖ‖∞ / d) Σ ‖[tᵏ](NP−DP′)‖∞ / ((k+1)d).

The low coefficients vanish by construction if computed with enclosures.
Only the last few products need to be formed. Apply the enclosed transfer
to the incoming column. This separates rounding of the recurrence from
uncertainty in the initial value. Interval operations include input and
rounding errors. When the input is a numerical atlas the statement is
conditional on its state error, as for every other chart.

## Frames and trace laws

Use σ=diag(1,−1). All deformation matrices B below satisfy
$A_z-B_λ+[A,B]=0$. Number columns by the lifted rays in the Julia
docstring. At each change of basis the old and new columns with the
same formal exponent differ by a multiple of the shared column.
The determinant normalization follows by taking the limit between the
recessive sectors (equivalently the usual unitriangular Stokes theorem).
The computation divides determinants and does not assume this identity.

* PI has $A=[-v,2λ²+2uλ+z+2u²;2(λ-u),v]$,
  $B=[0,λ+2u;1,0]$. At λ=s² remove
  diag(√s,1/√s)[1,1;1,−1]. This gives precisely C in the code,
  φ=4s⁵/5+zs. The shear contributes −1/(2s) in both off-diagonals.
  Our positive z convention reflects the tritronquée oracle. The two
  vanishing multipliers and the three i's use the normalization of
  [Kapaev](https://arxiv.org/abs/nlin/0404026).
* PII has $A_{11}=-i(4λ²+z+2u²)$,
  $A_{12,21}=4λu±2iv-α/λ$ and $B=[-iλ,u;u,iλ]$.
  Thus φ=−i(4λ³/3+zλ). Negating λ exchanges the two components, so
  the multipliers repeat after three rays. The trace of the half-turn
  composed with that exchange gives
  $s_0+s_1+s_2+s_0s_1s_2=2i\sin(πα)$, also at resonance by continuity.
  The Airy data are (−k,k,0) in this gauge.
* PIV has $A=(λ+z)σ+Q+R/λ$, $B=λσ+Q$. Write
  $Q=[0,U;V,0]$, $R=[a,b;c,-a]$. Zero curvature gives
  U′=−2zU+2b, V′=2zV−2c and R′=[Q,R], hence
  $m=a+UV/2$, $θ²=a²+bc$ are constants. Set u=−2b/U.
  Then u′=u²+2zu+4a and
  a′=2(a²−θ²)/u+u(m−a). Eliminating a gives exactly
  α=−1−2m, β=−8θ². The phase is λ²/2+zλ+m log λ.
  Resetting U to one conjugates the shears by a diagonal matrix.
  Consecutive products are unchanged. The product of four shears times
  exp(−2πimσ) has trace 2cos(2πθ), since it represents a negative
  loop about zero in the initial basis.

## Two irregular ends (PIII, γδ ≠ 0)

Write $A=pzσ+R/λ+zT/λ²$, $B=pλσ+Q/z-T/λ$, R=mσ+Q,
Q off-diagonal (U,V), T=[a,b;d,−a]. Coefficient comparison gives

    R′ = 2p z [σ,T] + [Q,R]/z,     zT′ = [R+Q,T].

Thus m, c²=a²+bd and 2cn=tr(RT) are constant. Put u=zb/U. Then

    u′=(1+4m)u/z − 4p u² − 4a,
    a′=4(c²−a²)/u + 4(ma−cn)/z.

Elimination gives α=−8p(2m+1), β=16cn, γ=16p², δ=−16c².
Set U=1, solve successively for a,b,d,V. At infinity the phase is
pzλ+m log λ. At zero set μ=1/λ, diagonalize T by the columns
(b,±c−a), and use phase −czμ−n log μ. Comparing bases at λ=μ=1
gives the connection matrix. Separate diagonal changes at the two ends
leave the products of opposite Stokes multipliers and the product of
the two diagonal entries divided by the determinant invariant.

## Two regular poles (PV, δ ≠ 0)

Take $A=kzσ/2+R_0/λ+R_1/(λ−1)$, $B=kλσ/2+Q/z$,
$R_0+R_1=mσ+Q$. Then $R_j′=[jkσ/2+Q/z,R_j]$. Write
$R_j=[a_j,-w_j(a_j+h_j); (a_j-h_j)/w_j,-a_j]$ with
$(h_0,h_1)=(A_0,A_1)$ constant. Set a=a₀, u=w₁/w₀.
The diagonal gauge w₀=1 at the evaluation point gives

    U=−(a+A₀)−u(m−a+A₁),    V=a−A₀+(m−a−A₁)/u,
    za′=U(a−A₀)+V(a+A₀),
    z(u′−ku)=(1−u)[(1−u)(m−2a)−(1+u)(A₀+A₁)].

Differentiating the last equation and eliminating a gives PV with
α=(m−A₀+A₁)²/2, β=−(m+A₀−A₁)²/2, γ=k(1−2A₀−2A₁),
δ=−k²/2. The phase at infinity is kzλ/2+m log λ. Compare both
regular meridians in the same recessive basis. A change of diagonal
gauge leaves their diagonal entries and the product of the two shears
unchanged. For both PIII and PV ray labels use the principal argument
of pz and cz (kz for PV). In μ subtract π explicitly to keep the marking
continuous across the positive real deformation axis.

## Local inversion with a radius

Use two independent scalar data as local coordinates, for example the
two vanishing Stokes multipliers of the tritronquée. Let f be the
direct map minus the target. Failure of a particular coordinate pair
to give an invertible Jacobian need not be a singularity of the inverse
problem. At a pole move the evaluation point and use an ordinary germ
of a Padé chart that covers the pole.

Newton iteration is only a way of guessing a centre c. Here is a
separate test of that centre, including uncertainty in the target.
Use complex max norms. Enclose f on the polydisc c+B(R) by the direct
algorithm with both input radii R. Throughout, the parameters, sectors,
evaluation point and marking are fixed. The finite transports depend
holomorphically on the state by Picard iteration. For the exterior
Volterra series, take the higher rounded correction coefficients fixed
throughout this ball, keeping the low order cancellations exact. The
same uniform integral bound then proves holomorphic dependence by
normal convergence. Denominators in all the gauges and ratios must
exclude zero. Let M bound the variation from f(c) on this polydisc.

Use the forward secants of step δ in both coordinates as a matrix S.
Cauchy on the line c+ζv for each unit direction bounds the remainder
at distance t after the linear part by

    L(t) = M (t/R)² / (1−t/R).

Consequently the norm of the Jacobian minus S is at most 2L(δ)/δ.
For 2r and δ smaller than R, verify that

    ‖S⁻¹‖ (‖f(c)‖ + L(2r) + 4r L(δ)/δ) < r/2.

Then h ↦ h−S⁻¹f(c+h) sends B(2r) into B(r/2). Cauchy on radius r
in every direction from B(r) makes it a contraction there. This proves
existence and uniqueness in c+B(r), for every target in the input
boxes. It says nothing about other branches or additional redundant
data. The returned radius is absolute in both u and v. Grow the atlas
from this germ with the ordinary inherited error of DESIGN §3.

## A reducible fibre matters (Clarkson–McLeod at PIV(1,0))

Here the quotient by diagonal gauge needs care. All four neighbouring
products vanish on the Riccati family u′=−2zu−u². They cannot distinguish
solutions. In the notation of [Xia, Xu and Zhao](https://arxiv.org/abs/2301.05807)
this is the parabolic cylinder of index zero. With
$J(z)=∫_z^∞ e^{-x²}dx$ the solution is
$u=κe^{-z²}/(1-κJ(z))$. At negative infinity the coefficient of exp(−z²)
is κ/(1−√πκ) unless √πκ=1. At that value u ∼ −2z. Between the two
ends a real pole occurs exactly for √πκ>1.

Read κ by a ratio of two *non-adjacent* multipliers. With U=1 a global
second column is exp(−λ²/2−zλ)(−1/2,λ+z+u/2). Substitute a=−u(z+u/2)
in the PIV frame to check. The ratio of the first entries of the
first and second columns has derivative

    −4 (1−u/(2λ)) exp(λ²+2zλ)

by the unit Wronskian. Its recessive normalization at ±i∞ is zero.
Thus s₀ integrates this derivative from i∞ to −i∞ to the right of zero,
s₂ from −i∞ to i∞ to the left. At z=0 the Gaussian integral and the
two clockwise semicircles give s₀=4i√π−2πiu, s₂=−4i√π−2πiu.
The ratio survives diagonal gauge, so $1+s_0/s_2=√πκ$ everywhere
by continuation (including the case of a pole at zero by a limit).
