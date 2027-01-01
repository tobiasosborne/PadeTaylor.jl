# The Its–Kapaev connection in the linear PIV frame

Write PIV(2a,0), m=−a−1/2, in the gauge of bounds.md. The Clarkson–
McLeod solution has q ∼ κ D_{a−1/2}(√2 x)². Our spectral variable
has a quadratic phase, whereas the shears used by Its and Kapaev
have a quartic phase. In particular the positions of their zero
multipliers do not carry over. The conversion we use is

    κ √π Γ(−m) = 1 − exp(−2πia) s₀/s₂.

It also recovers the reducible calculation in bounds.md at a=1/2.
Take real −1/2<a<1/2 for the following argument. The connection
from κ to the oscillation at negative infinity uses (1.18),(1.21),
(1.23) in [Xia, Xu and Zhao](https://arxiv.org/abs/2301.05807).
The logarithmic and phase parameters are enclosed, independently
of the accuracy of the leading asymptotic term at finite x.

## Converting the multipliers

Shift η=λ+x. The system tends on compact sets to the Weber system
with diagonal η,−η and off-diagonal 1,2m. Normalize both imaginary
recessive columns by multiplying by exp(x²/2), so their first entries
are asymptotic to exp(η²/2) η^m on their own rays. Use arguments
−π/2,+π/2, avoiding λ=0 on the left. The two columns converge on
compact η sets to the Weber solutions with those normalizations.

Here are details justifying the moving endpoint in this limit.
The upper residue entry b is −q/2, its diagonal d is ∼−xq and its
lower entry c is ∼2x²q. The lower constant entry is 2(m−d).
On the imaginary η rays |η−x|≥max(x,|η|). Use the degree-one
formal change I+F₁/η of the constant off-diagonal part first. In
the transformed equation the diagonal 1/η coefficient is m−d;
the residue restores m with error d x/(η(η−x)). Remove the
off-diagonal residue to first order as well, by a change with
off-diagonal entries −b/(2η(η−x)), c/(2η(η−x)). After these
steps the residual is bounded by a constant times 1/|η|², uniformly
for large x, since x d is bounded. The inward diagonal propagator
has norm ≤1 on sufficiently distant rays. The argument of bounds.md
therefore gives uniform tails and convergence by dominated convergence.

At η=0 the determinant of lower-ray then upper-ray columns tends to

    W = 2^(1−m) i √π / Γ(−m).

Indeed their upper entries are
2^(−m/2) exp(±iπm/2) D_m(∓i√2 η), and the lower entries are
the derivatives minus η times the upper entries. Use the values
[at zero](https://dlmf.nist.gov/12.2) and gamma duplication.
The shear across the negative real ray thus has
exp(x²) s₂ → −exp(2πim) W, including the full turn of η^m.

At the positive real ray the two paths pass on opposite sides of the
residue. On the segment from η=0 to x−1/x both growing columns have
upper entry asymptotic at the endpoint to exp(η²/2)η^m, lower entry
smaller by O(1/x). Indeed, after the same first Weber change with
constant entries 1,2m, remove the growing scalar exponential. The
diagonal propagator is bounded forward for large η, the Weber residual
has integral O(1/η_start), and the perturbation from d and the residue
has integral O(x²|q| log x). Variation of constants followed by
η_start→∞ gives the upper limit. The decaying component is O(1/x)
by splitting the integral at x/2 and using exponential damping.

For the last interval λ∈[−1/x,0) remove I+R log(−λ), exact since
R²=0. In the scaled variable xλ the remaining coefficient tends in
integral norm to diag(1,−1). The conjugation error is bounded by a
constant times ‖R‖(log x+|log|xλ||+1)², with vanishing integral.
Thus the two regularized values f₋,f₊ at zero have first component
∼ exp(x²/2)x^m and second component o(exp(x²/2)x^m).
Continuing below and above to positive λ multiplies them by
I+iπR and I−iπR respectively. The determinant changes by
−2πi det(f₋,R f₊) ∼ −2πi c exp(x²)x^(2m).
Since q ∼ κ 2^(−m−1) x^(−2m−2) exp(−x²), the ratio of the two
shears gives the displayed formula. This ratio is independent of x.

## An independent decaying seed

With q=y² the equation is regular:
y″=(x²−2a)y+2xy³+3y⁵/4. Put d=D_{a−1/2}(√2 x),
Y=y/(√κ d), r=|κ|d². On x≥X≥1 the integral representation
[of D](https://dlmf.nist.gov/12.5) gives
d(s)/d(x) ≤ exp((x²−s²)/2) for s≥x. Integrate

    (d²Y′)′ = d²(2xκ d² Y³ + 3κ² d⁴ Y⁵/4)

backwards from Y=1 at infinity. On |Y|≤2 the derivative is bounded
by 4r+4r²/x, integrating the Gaussian powers. The displacement is
bounded by (4r+4r²/x)/(2x), and the Lipschitz bound is
(6r+10r²/x)/(2x). If both are below one this is a contraction.
The comparison uses the uncorrected seed at X=15 where the relative
errors are below 1e-96. Its nonlinear transport is an independent
numerical check, without a claim of interval propagation.

## The full −2x tronquée family of PIV

Use the equation and gauge of bounds.md, m=−(1+α)/2, θ²=−β/8.
Consider solutions q with the full power expansion −2x−α/x+…
as x→+∞. The two lateral solutions extend this expansion into
the adjacent sectors. Equivalently take a pure power solution on
each neighbouring oscillatory ray, with the expansion to all orders.
Measure h by subtracting their mean from q and dividing by
x^(−2α) exp(−x²), in the limit. The formula for the four successive
products in our numbering is

    (p+dh, 0, 0, p−dh),      E=exp(−2πim),
    p=E(cos(2πθ)−cos(2πm)),
    d=i π^(3/2) E 2^(−2m) / (Γ(−m−θ) Γ(−m+θ)).

Here is a derivation. It only uses the power expansions to identify
the lateral solutions. It does not estimate the error of their
finite-distance construction by `tronquee`.

### Which multipliers vanish

Retain the deformation gauge U′/U=−2x−q, normalized by U∼x^α.
Thus all four shears are constant. For local estimates conjugate by
diag(1/U,1) and use subscripts n for the resulting normalized
coefficients. In this frame

    A = (λ+x)σ₃ + [0,1;Vₙ,0] + [a,b;c,−a]/λ,
    b=x+O(1/x), a=m+O(1/x²), Vₙ=2(m−a), c=O(1/x).

On the vertical through −x use the two odd columns recessive at
its opposite ends, with the logarithm lifted through arg λ=π.
Their leading common scalar is exp(φ), φ=λ²/2+xλ+m log λ.
After removing this scalar each is (1,0)ᵀ+O(1/x) down to the
saddle. In particular their wedge there is exponentially small,
even after restoring U. Therefore s₂=0.

For details the same estimate works on a horizontal through −x
when |Im x| is comparable with |x|, with the even columns,
exp(−φ) and (0,1)ᵀ. On either line put η=λ+x. Then
|λ| is bounded below by a fixed multiple of |x|+|η|.
Make the change I+[0,−1;Vₙ,0]/(2λ). The diagonal now agrees
with φ′σ₃ up to O(1/|λ|²). The off-diagonal remainder has
size O(1/|λ|²+1/|xλ|), since the terms ±η/λ from the commutator
leave b−x and c−xVₙ in the numerator. For |η|≥|x| remove that
off-diagonal term once more by dividing the upper and lower
entries by −2η and 2η respectively. Its derivative and the products
with the first remainder are O(1/|λ|²) there. The change at the
join is O(1/|x|²) or smaller. All remaining integrals are O(1/|x|).
The inward exponential propagator is bounded by the Gaussian
times at most a fixed power of 1+|η_outer−η_inner|/|x| in the
damped entry. Variation of constants proves the asserted estimates.

On the horizontal, the wedge of the even columns is proportional
to exp(x²) times powers. In the lower adjacent sector it is s₁
up to a sign and gauge, in the upper sector s₃. Taking Re x²<0
shows that the respective lateral solutions have s₁=0 or s₃=0.
One can also work exactly on arg x=±π/4. The estimates there
already imply vanishing if Re α<−1/2, by the bound
O(|U| |x|^(−2 Re m−1))=O(|x|^(2 Re α)).
The pure power solutions on those rays depend holomorphically
on α,β. To see this locally, subtract a sufficiently long formal
sum and write the error system in t=x² with entries the error
and its t derivative. Its constant matrix has eigenvalues ±1,
the linear correction is O(1/t), the forcing O(|t|^(−N−2)) for
any prescribed N by taking enough terms, and the nonlinear
remainder is bounded by a constant times the squared error.
On an imaginary t ray the constant propagator is bounded.
Integration from infinity in the norm sup |t|^N times the vector
norm costs at most C/N for the linear correction and O(T^(1−N))
on the nonlinear unit ball beyond |t|=T. First choose N then T
on a compact parameter neighbourhood. Uniform contraction gives
the stated dependence and uniqueness among pure power solutions.
Thus the vanishing extends also to the other α on that ray.

### The absolute normalization at the regular pole

To find s₀ take ξ=2xλ and conjugate the normalized equation again
by diag(1/x,1). Its limit is the Kummer system

    Y′=(σ₃/2 + [m,1;θ²−m²,−m]/ξ)Y.

The first columns at angles ±2π/3 converge after normalizing the
leading coefficient of exp(ξ/2+ξ²/(8x²)) ξ^m to one. Indeed
the off-diagonal entries before this limit are
1/(2x²)+b/(xξ) and Vₙ/2+xc/ξ. Divide these by
∓(1+ξ/(2x²)) for the first off-diagonal change. It is O(1/ξ)
uniformly on those rays. The diagonal correction is their product
divided by 1+ξ/(2x²), equal to Vₙ/(2ξ)+O(1/ξ²). This restores
the coefficient m. The remaining terms, including the derivative
of the change, are O(1/ξ²) uniformly. Both exponential terms decay
on these rays. The inward bound and compact convergence justify
passage to the limit at a fixed base point.

For the limiting Kummer system use the two coefficients of
[matching.md](matching.md), with upper residue 1. In a row r=±θ
the first column at argument ±π has coefficient
exp(∓iπ(r−m)) Γ(−2r)/Γ(−m−r), the second at zero has coefficient
−Γ(−2r)/Γ(1+m−r). Subtract the lower-ray first column from the
upper-ray one and divide by the second. Reflection gives
2πi/(Γ(−m−θ) Γ(−m+θ)), with exceptional values by continuity.
Restoring the column scales gives the factor (2x)^(−2m)/(xU),
so in the deformation gauge

    s₀=2πi 2^(−2m)/(Γ(−m−θ) Γ(−m+θ)).

The trace law of bounds.md now gives s₀(s₁+s₃)=2p.

### Changing the free shear

First suppose s₀≠0 and 2θ is not an integer. Compare two
solutions in their deformation gauges, setting t=Δs₁=−Δs₃.
Since s₂=0 the changes of the two jumps can be placed on the
single upward vertical λ=−x+iy. The ratio R of the new frame
to the old has no other jump. Near zero their local right
monodromies coincide, and the distinct eigenvalues prescribe the
same Frobenius powers, so the ratio is regular there. On the line

    R₊=R₋(I+t f [−f₂,f₁]),

where f is the common first column of the old frames (the contour
is lifted through π). Thus the jump perturbation is exponentially
small in both L² and L∞ by the vertical estimate, up to fixed
powers of x. The Cauchy projection on a line has L² norm one
by Fourier transform. Neumann inversion gives R₋−I exponentially
small in L² as well. In R=I+R₁/λ+R₂/λ²+… the moments of the jump
may therefore replace R₋ by I at a cost O(poly(x) exp(−2x²)),
also for the first moment by Cauchy–Schwarz. In particular

    (R₁)₁₂ ∼ −t/(2πi) ∫ f₁² dλ
             ∼ −t exp(2πim) x^(2m) exp(−x²)/(2√π),
    (R₂)₁₂ ∼ −x (R₁)₁₂

for nonzero t. These follow from η=iy and the ordinary Gaussian
integral. The diagonal entries of R₁ are smaller than its upper
entry by O(1/|xU|) by the normalized column estimate. Comparing
constant and 1/λ coefficients in R′=ÃR−RA yields
ΔU=−2(R₁)₁₂ and

    Δ(qU)=4(R₂)₁₂+4x(R₁)₁₂+2(Ũ(R₁)₂₂−U(R₁)₁₁).

Consequently Δq ∼ −4x(R₁)₁₂/U, giving
Δh=2 exp(2πim) t/√π. The lateral products are 0 and 2p in
the first position, so centering at their mean gives the result.
If t=0 the ratio is identically I. At exceptional parameters
the displayed products extend by continuity of the lateral family.
Equivalently start from a lateral frame and perform the small jump
construction above for the prescribed constant t. It preserves the
local exponents and the right monodromy
there and depends holomorphically on the parameters. The resulting
logarithmic derivatives have unchanged formal type and no new
singularities by cancellation of the constant jumps, so the same
zero-curvature equations hold. This continuation determines the
products even when they lose the ability to distinguish h.

## The two small algebraic families of PIV

Write q∼c/x on x>0, β=−2c², c≠0 and use the **signed** θ=c/2.
Keep m=−(1+α)/2, E=exp(−2πim) and set ν=m+θ, A=exp(2πiν).
The change of the solution from the lateral mean is measured in
units x^(−2−2m−6θ) exp(−x²). The product formula is

    (P, A−1, 1/A−1, −P/A),
    P = −E(A−1) cos(2πθ)
        − i π^(3/2) E exp(iπν) 2^(2+2θ+ν) h / (Γ(1+ν) Γ(1+2θ)).

Here the change of h alters the jump at the regular pole instead
of the jump through the saddle.

### The three fixed shears

Normalize U∼exp(−x²)x^(−2θ), so the deformation gauge is fixed.
In the U=1 frame a=−θ+O(x^−2), b=−θ/x+O(x^−3),
Vₙ=2ν+O(x^−2), and the lower residue entry is O(1/x).
At η=λ+x fixed we obtain the Weber system with diagonal η,−η
and off-diagonal 1,2ν. Denote its shears on the same lifted rays
by wⱼ. Then w₀=W=2^(1−ν)i√π/Γ(−ν), as in the Weber determinant
above. The half-turn gives w₂=−A W. The entire Weber system has
product of the four jumps diag(A,1/A), so w₁w₂=A−1,
w₂w₃=1/A−1.

On the four rays for columns 0 through 4 at the saddle, tilt the
rightward ray of column 0 slightly upwards and that of column 4
slightly downwards to keep λ away from zero. The negative real
ray is on the lift through π. The matching factor for the first
column, relative to the Weber normalization, is

    exp(−x²/2) (−x)^(−θ),

and its inverse applies to the second column. Indeed the diagonal
primitive in the overlap is λ²/2+xλ+(m−a) log η+a log λ.
It agrees with the prescribed formal logarithm at infinity.
For uniform estimates first remove the constant off-diagonal
entries by I+[0,−1;Vₙ,0]/(2η). This produces the stated primitive
and an error O(1/|η|²+1/|xλ|). On these tilted rays
|λ|≥C(|x|+|η|). For |η|≥|x| remove the remaining off-diagonal
residue by one further division by ∓2η as above. Hence the error
integral beyond |η|=M is O(1/M), uniformly as |x|→∞. The inward
bound followed by compact convergence, then M→∞, proves matching.
Since a+θ=O(x^−2), its product with log(−x) tends to zero.
Restoring U gives

    s₁=exp(2πiθ) w₁,   s₂=−exp(2πim) W,   s₃=exp(2πiθ) w₃.

For either lateral solution take x just beyond arg x=±π/4 in
its neighbouring sector. The vertical through the saddle can
then be tilted by less than π/4 so that the origin lies to its
left when oriented upwards. Its two rays, now columns −1 and 1,
match on the lift through zero. The arguments of −x are arg x∓π,
so the two lateral s₀ are exp(±2πiθ) W. All these estimates use
the expansion on proper subsectors of the respective power sectors.

### The variable shear

First take 0<Re θ<1/2 and generic ν. By the three fixed shears
s₁+s₃+s₁s₂s₃=0. In the frame just before the positive ray the
monodromy exp(2πimσ₃) J₃⁻¹J₂⁻¹J₁⁻¹J₀⁻¹ is lower triangular,
with bottom diagonal exp(2πiθ). The second column f on that ray
therefore has exponent θ. For t=Δs₀, take a ratio of two frames
as before. Its only jump is I+t f [f₂,−f₁] on the positive ray.
The ratio is bounded at zero, since there the differing local
triangular connection factors contribute powers λ^(2θ).
Use a common conjugation by diag(1/U,1) for the integral equation.
Its jump perturbation has the extra small factor U.

For λ>0 the second column in the normalized gauge satisfies, in
the scale ξ=2xλ with x→+∞,

    f₂ ∼ x^(−ν) λ^θ exp(−ξ/2),   f₁/U ∼ −f₂/(2x).

For clarity, multiply its first row by x before taking the limit.
The limiting ξ-system has diagonal 1/2−θ/ξ and its negative, upper
entry 1/2−θ/ξ and zero lower entry. The recessive vector has the
constant ratio −1/2. For the matching at large ξ use the first
off-diagonal change as above with the additional upper term
−b/(2ηλ) and lower term equal to the lower residue divided by
2ηλ. In the row-scaled system the first upper change is bounded,
the lower O(x^−2), and the inverse exists for large x, ξ≥M≥1.
The derivative of the first upper change need not be small in
integral. Its effect on the recessive vector is small since it
is off-diagonal and its convolution has the damping factor
exp(−(ξ_outer−ξ_inner)). More explicitly the diagonal errors
are O(1/|η|²+1/(xλη)+1/(x²λ²)) in λ and have integral
O(1/x+1/M). In ξ the off-diagonal errors are O(1/x²+1/ξ²);
the lower entry has integral O(1/x+1/M). Removing the diagonal
scalar leaves a bounded inward propagator with exponential damping
in the upper entry for M large. Variation of constants gives
uniform matching to the recessive vector and a polynomial times
exp(−ξ/2) majorant after extracting x^(−ν−θ). At ξ≤1 the
Frobenius series with exponent θ bounds the rescaled solution
by C ξ^Re θ, using its bounded value at 1. This proves convergence
of the moments by domination.

Thus the same Cauchy projection estimate, extended by zero to the
negative ray, gives

    ΔU ∼ −t/(πi) ∫₀^∞ f₁² dλ
       ∼ −t U² x^(−2ν) Γ(1+2θ) / (4πi x² (2x)^(1+2θ)).

Integrating Δq from x to infinity gives ΔU/U to first order by the
deformation equation. Equivalently compare with the Gaussian tail
of the decaying variational solution. Its power follows by inserting
q=c/x+O(x^−3) in the variational equation through constant order
in the potential. Hence t=−iπ 2^(2+2θ) Δh/Γ(1+2θ). Multiply
by s₁ and use gamma reflection to obtain the displayed slope.
The mean of the two lateral s₀ gives its constant term.

The identity extends in the parameters wherever the family is
defined by its two lateral germs and one exponential. For local
analytic dependence use the same contraction on the adjacent
oscillatory rays as above, factoring c/x from the solution to
keep its reciprocal regular. On the central ray the difference
from a lateral solution solves the variational equation plus a
quadratic analytic remainder. After taking out the decaying
exponential and its power, the scalar equation in t=x² is
v″−(2+O(1/t))v′=O(1/t²)v+O(poly(t)exp(−t))v² for bounded v
and v′ (the quadratic term may also involve v′). Integrate first
with the decaying backward kernel for v′ and then from the
prescribed v(∞). In sup(|v|+t|v′|) the linear correction and
the local Lipschitz bound of the nonlinear term are O(1/T)
for t≥T on any fixed parameter compact with c≠0. The coefficient
of the exponentially small difference of the two lateral
solutions is holomorphic as well, by the same variational
equation for their difference with the averaged linearization.
This justifies continuation even at vanishing reciprocal gamma
factors. The inverse requires a nonzero slope.

## The −2x/3 family on the diagonal

Take arg x=π/4, q∼−2x/3+α/x, U∼x^(−α) exp(−2x²/3).
Set H=exp(2πim) and

    p = H cos(2πθ)−1/2,
    d = 3^(1/4) √π exp(iπ(4m/3−1/12)).

If h multiplies exp(ix²/√3) relative to the lateral mean, then
the four invariant products are

    (−bf, b, −1, f),    b=p+dh,   f=H^(−2)(p−dh).

The square in the first product is essential.

### A saddle on the two sheets

In the frame U=1 set λ=xs, D=diag(1,x), and remove D on the
left. In the s-equation the coefficient of x² factors as

    (1+1/(3s)) [s+2/3,1;−4/9,−s−2/3].

Uniformize the two sheets by w, writing

    s=(1−w)²/(3w),    r=√(s(s+4/3))=(1−w²)/(3w),
    φ=√s (s+4/3)^(3/2)/2,     φ′=(1+1/(3s))r,
    F=[1,−3w/2;−2w/3,1]/√(1−w²).

At the first infinity w→0 take r∼s and φ=s²/2+s+1/3+…
The columns of F diagonalize the leading term and F⁻¹F′ has
zero diagonal. The diagonal part at order one is (m/r)σ₃.
Indeed a=2x²/9+m/3+O(x^−2), and the square of the spectral
eigenvalue in λ is (λ+x)²+2m+C/λ+θ²/λ² where
C=2xa+c+bVₙ=4x³/27+2mx/3+O(1/x). Expansion gives the stated
coefficient, which extends through the common zero of the
leading matrix. Its primitive is m log(1/(3w)).

The saddle s*=−1/3 on the upper lip has w*=exp(−iπ/3) and
φ*=i/(2√3). Follow the two inverse images of φ=φ*+it, t≥0.
They leave vertically, one into the upper half s-plane, one into
the lower. They escape to the rays π/4,−π/4 in s. For instance
s(s+4/3)^3=−4(Im φ)^2 has two roots with Re s>−1/3 for large
Im φ, one in each half-plane. Neither can cross the vertical
through −1/3 away from the real axis, by taking the imaginary
part there. At the saddle those two roots meet. In λ the incoming
end is ray 4 and the outgoing end ray 1, with the path passing
to the left of zero. On the first half use the second canonical
column at ray 4, on the second the first at ray 1.

More precisely at the saddle the latter has the asymptotic vector

    f₁ = D (1,−2w*/3)ᵀ (x/(3w*))^m
         exp(x²(φ*−1/3))/√(1−w*²)

up to o(1) inside the vector. The former has the corresponding
second-column formula with D/x, vector (−3w′/2,1)ᵀ, w′=1/w*,
opposite scalar exponent, power (x/(3w′))^(−m) and denominator
√(1−w′²). Here the logarithm in that power includes a full
turn, since the argument of λ at its infinity is 2π.

To justify the approximations, the two paths avoid s=0 and
s=−4/3. In the F frame leave an interval of length |x|^(-1/2)
on each side of the saddle unchanged. On the rest remove the
off-diagonal term of order one by division by ∓2x²φ′. Near the
saddle the change is O(|x|^−2/|s−s*|) and its differentiated
error integrates to O(|x|^(−3/2)). At infinity the order-one
off-diagonal terms are bounded and their derivatives integrable.
There one may equally use the exact eigenvectors, normalized
to I at infinity. They differ from F by O(|x|^−2/|s|), with
derivative O(|x|^−2/|s|²). The exact eigenvalue differs from
x²φ′+m/r by O(|x|^−2/|s|²) since the formal logarithm is
exactly m. Thus all errors are integrable, including the O(1)
field on the short segment. Inward propagation after scalar
removal is bounded by the monotone exponential with at most
polynomial factors absorbed by its damping. This gives uniform
o(1) errors including at the saddle. The same argument applies
on a bounding ray where x² is real, using inverse images
φ=φ*−sign(x²)t. The paths then avoid the other critical values
0 and −φ*, and escape in the corresponding adjacent decay
directions. Equivalently rotate the direction of the half-line
continuously from i to ±1, keeping its imaginary part nonnegative
so no other critical value is encountered.

The wedge of the two columns is 1+s₂s₃. It tends to zero
exponentially at the saddle. On the bounding rays the two leading
vectors are proportional and their scalar product after restoring
the determinant factor det(D)/x stays bounded, so the wedge still tends
to zero. Isomonodromy gives s₂s₃=−1 exactly. Rotating this
argument through ±π/2 swaps the roles of the two sheets and
shifts the ray labels by ±1. The two lateral solutions on their
shared bounding rays therefore have s₁s₂=−1 and s₃s₄=−1
respectively. Notice s₄=H²s₀. The trace condition is now
1+s₁s₂+s₃s₄=2H cos(2πθ). This gives p as the mean of the
two lateral s₁s₂.

### Varying the diagonal amplitude

Since f₄=−f₁/s₂, the ratio of the two saddle normalizations gives

    s₂,ₙ ∼ −(2ix/3)(x/3)^(2m) H exp(−2x²/3).

Here the subscript n denotes U=1. In deformation gauge s₂ is
therefore the same nonzero constant for the entire family.
For Δb=Δ(s₁s₂), hold s₂,s₃ fixed as above. The product
J₁J₂J₃J₄=[1+s₁s₂+s₃s₄,s₃;s₂,0] is unchanged, so the ratio
of two frames extends across zero by the same Frobenius argument.
The only jump of the ratio in the common normalized gauge can be
placed on the above path from ray 4 to ray 1. Its perturbation
is (Δb/s₂,ₙ) f₁[−f₁₂,f₁₁], where the two subscripts on f denote
column and component. Indeed the change of s₄ is s₂² times that
of s₁, and the incoming leg reverses direction. This jump is
exponentially small in both norms as before. Cauchy projection
is bounded uniformly on the dilated curve. For example on each
smooth finite arc subtract the line kernel in arclength, leaving
a bounded kernel. At infinity the two ends are asymptotic to
straight rays with integrable derivatives of the tangent. The
cross kernel between ends is bounded by C/(u+v) in the two
arclengths, bounded on L² by the weight u^(−1/2).

The first moment at infinity now gives

    ΔU/U ∼ Δb/(πi) ∫ f₁₁²/s₂,ₙ dλ
          ∼ Δb 3^(3/4) exp(3πi/4−4πim/3)
              exp(ix²/√3)/(2√π x(1−w*²)).

Indeed φ″(s*)=−i√3 and the tangent in λ points at 3π/4.
The Gaussian integral contributes exp(3πi/4)√π/3^(1/4),
with the tails dominated by exp(−2|x|²t). Since U′/U=−2x−q,
the left side also has leading coefficient −√3 Δh/(2ix)
times exp(ix²/√3), by integrating the difference along the ray.
This proves Δb=d Δh. As for the other branches the pure power
solutions and their exponentially small differences depend
analytically on the parameters by the same contraction with the
constant frequencies ±i/√3 in x². The products extend through
resonances by continuity.
