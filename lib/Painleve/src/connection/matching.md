# Matching at zero without evaluating a divergent large-argument series

## PV, two regular poles

Take the gauges in bounds.md and let the deformation variable t decrease
to zero on the positive ray, k>0. Suppose q=1+L t^ρ(1+o(1)),
0<Re ρ<1, with the derivative given by critical.md. Set h=ρ/2,
A=h₀, B=h₁, ℓ=A+B−h. Work off the divisors of the formulas below.
The first-order equations give

    a ∼ ℓ t^(−ρ)/L,    U → −m−h,    V → m−h.

Diagonalize R=R₀+R₁ as E H E⁻¹, H=diag(h(t),−h(t)), h(t)→h.
Normalize the first row of E to (1,1). Its second row tends to
((m−h)/(m+h),1). In this basis R₀ has fixed limiting diagonal entry
(h²+A²−B²)/(2h) by the two determinants. The lower entry is asymptotic
to 2hℓ t^(−ρ)/((m+h)L), by the leading rank-one matrix
a[1,−1;1,−1]. The upper entry follows from the determinant. Thus
(kt)^(−H) E⁻¹ R₀ E (kt)^H tends to a matrix S with lower entry

    c = 2h ℓ k^ρ / ((m+h)L).

All exponent errors times log t tend to zero by the convergent powers.

In x=ktλ the outer equation tends to F_x=(σ/2+R(0)/x)F. In the
rescaled eigenbasis above the inner equation tends to
Y_λ=(S/λ+(H(0)−S)/(λ−1))Y. To justify matching, in the outer equation
remove E x^H on the left. The regular term is integrable near zero,
bounded by a constant times |x|^(−Re ρ−ε) for any sufficiently small
ε>0. The difference from replacing the two poles by R/x is
kt R₁/(x(x−kt)) before changing frame. On kt M≤x≤1, M≥2, its
transformed norm is bounded by a constant times

    (kt/x²) (1 + (x/(kt))^Re ρ(t) + (kt/x)^Re ρ(t)),

where ρ(t)=2h(t). Its integral is O(M^(−1+Re ρ+ε)), uniformly in
small t. Start at x=1 where recessive solutions converge by the
exterior Volterra bound and ordinary continuous dependence. Variation
of constants now compares the outer solutions with the limiting
ones down to x=kt M. At fixed M the rescaled inner equation converges
on every compact path avoiding 0,1. The inner solutions normalized by
(I+O(1/λ))λ^H at infinity have error O(M^(−1+Re ρ)) after removing
λ^H on the left. Taking first t→0 and then M→∞ proves the matching.
The path from positive x to the base point goes above the regular poles.

### The two constant matrices

Use the outer recessive basis at arguments −π,0, ordered first and second.
Its small-x coefficient matrix C in E x^H has rows indexed by r=h,−h:

    C[r,1] = exp(iπ(r−m)) Γ(−2r)/Γ(−m−r),
    C[r,2] = (m+h) Γ(−2r)/Γ(1+m−r).

Indeed the upper entry satisfies
u″+u′/x=(1/4+(m+1/2)/x+h²/x²)u. Use Tricomi U with parameters
(h−m,1+2h,−x) and (1+m+h,1+2h,x), respectively, extracting
exp(x/2)(−x)^h exp(−iπm) and (m+h)exp(−x/2)x^h.
These entries follow from [the two powers at zero](https://dlmf.nist.gov/13.2.E42).

For the inner system first set c=1. The lower entries in the infinity
basis have exponents r=h−1,−h with factors gᵣ=1/(1−2h),1.
Writing r′ for the other exponent they are

    gᵣ λ^r (1−1/λ)^B ₂F₁(A+B−r,−A+B−r;1+r′−r;1/λ).

This follows by eliminating the upper entry (the lower off-diagonal
is −1/(λ(λ−1))). [Gauss continuation](https://dlmf.nist.gov/15.8.E2) to zero through the upper half
plane gives the matrix D with rows u=A,−A and columns r:

    D[u,r] = gᵣ exp(iπ(r−u)) Γ(1+r′−r) Γ(−2u)
             / (Γ(B−r−u) Γ(1+r′−B−u)).

Thus the lower entry of M₀ in the inner infinity basis is c times
that of D⁻¹ exp(2πiAσ) D. Recover the diagonal scaling of the raw
recessive basis by comparing M₁ M₀ with C⁻¹ exp(2πihσ) C. Undo it,
then conjugate by C. The resulting lower entry determines c, hence L.
The total trace gives 2cos(πρ). This is a local inverse on the specified
power family. Resonances and vanishing comparison entries need another
coordinate. No claim is made that every character belongs to this family.

## PIII, two irregular ends

Take p,c>0, q∼L t^ρ with 0<Re ρ<1. Set h=(1−ρ)/4.
In the PIII frame, a/b→m+h and V→h²−m², hence R tends to
[m,1;h²−m²,−m]. With E,H defined as before, the second row of E
now tends to (h−m,−h−m). The lower entry of E⁻¹TE is asymptotic to
2h L t^(ρ−1), by its leading rank-one matrix. Its diagonal tends to
cn/h by the trace identity, and its upper entry follows from det T.
Use x=2ptλ and ξ=2ct/λ, with ε=xξ=4pc t². Thus

    S = lim ε^(−H) E⁻¹ T E ε^H,    S₂₁ = 2h L (4pc)^(2h).

The outer equation in x is the same Kummer system with U=1. In ξ the
rescaled inner equation tends to G′=(−S/(2c)−H(0)/ξ)G. The same
matching estimate applies with kt replaced by ε, R₁ by T/(2c),
and x(x−kt) by x². At the inner matching point ξ=1/M, remove
ξ^(−H) on the left. The normalized bases at the two irregular ends
converge on compact paths by the same uniform Volterra estimates.

Put E₃=[1,1;h−n,−h−n]. Diagonalize −S/c, choosing eigenvector
scales so the residue −H in the new frame has upper entry 1.
Its diagonal is n by tr(HS)=2cn. The Kummer connection matrix
therefore is D=C(n,h,1), where C(m,h,U) means the matrix above
with m+h replaced by −U in the second column. In the matched frame
the leading matrix at ξ=0 is W ξ^H D, where W is antidiagonal
since W H W⁻¹=−H. The identity
−S/c=W E₃⁻¹ σ E₃ W⁻¹ gives

    S₂₁ = −c (h+n)/h · W₂₁/W₁₂.

In the numerical basis at zero change columns from (−1,0) to (0,1)
to use the ξ arguments −π,0 in this order. The change is
J=[0,1;1,s₀] using the zero-end shears. In both frames the positive
turn is exp(2πimσ) times the inverse product of the two shears, with
−n replacing m before the J change at zero. Compare each turn with
its Kummer model as in PV to recover diagonal changes Dₓ and Dξ up
to scalars. If M is the measured connection matrix, then
W=C Dₓ M J Dξ⁻¹ D⁻¹ up to a scalar. Its ratio gives L. The exponent
comes from tr M_turn=2cos(2πh).

## Parameter domain of the matching

For III the limits use $tq\to0$ and $t/q\to0$, not $q\to0$:
in fact $a/b=m+h-ptq-V_{\rm power}/4$ where $V_{\rm power}=D F$
in critical.md. These two limits, $2\Re h<1$ in the matching
integral, and the leading power of b hold for the entire strip
$-1<\Re ρ<1$.

The formulas continue to complex p,c,k with positive real parts.
Fix the powers and amplitude and vary these parameters. On compact
subsets the local power solutions are holomorphic by the uniform
majorant. So are the canonical frames by the uniform Volterra
construction on locally fixed recessive rays, followed by ordinary
continuation. As a parameter varies, its normalizing ray rotates
by minus the change of argument. In the numerical gauges both ends
use these lifted arguments, including the offset −π for the reciprocal
ray. The deformed exterior arcs remain outside the finite poles.
Thus the markings vary continuously. The comparison identities
extend by the identity theorem, after clearing denominators on
the nonresonant domain. The logs of k and of 4pc stay on the
principal branch. This argument uses a positive time anchor.

The same continuation reaches a pure imaginary nonzero p,c or k
as a one-sided limit from the open right half-plane. The rays and
their prescribed lifts have finite limits there, with the same
uniform Volterra bounds on a small neighborhood and no collision
of the exterior arcs with finite poles. In the case where both
square roots are positive imaginary, use $\log(4p)+\log c$ to
retain the limiting argument $+π$ of their product. None of the
other steps uses a strict inequality on the arguments.
