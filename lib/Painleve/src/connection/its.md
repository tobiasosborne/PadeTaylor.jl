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
