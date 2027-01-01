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
These entries follow from the two powers at zero.

For the inner system first set c=1. The lower entries in the infinity
basis have exponents r=h−1,−h with factors gᵣ=1/(1−2h),1.
Writing r′ for the other exponent they are

    gᵣ λ^r (1−1/λ)^B ₂F₁(A+B−r,−A+B−r;1+r′−r;1/λ).

This follows by eliminating the upper entry (the lower off-diagonal
is −1/(λ(λ−1))). Gauss continuation to zero through the upper half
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
