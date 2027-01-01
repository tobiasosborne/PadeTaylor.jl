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
