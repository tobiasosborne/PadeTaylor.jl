# A one-complex-parameter PI chart on the negative axis

Here y″=6y²+z, z=−x<0, t=k x^(5/4), k=(4/5)24^(1/4).
Use the lifted ray labels of the spectral chart. For s₀=0 write

    y = y₀ + Δ,    y₀ = √(x/6)(1+h),    Δ=C x^(−1/8) exp(−t) f(t).

The reference y₀ has s₋₁=s₀=0. It is the rotation ω² y₃(ωz) of
the tritronquée (ω=exp(2πi/5)). In our normalization Theorem 2.2
of [Kapaev](https://arxiv.org/abs/nlin/0404026) gives
C=s₋₁ 2^(−11/8) 3^(−1/8)/√π. In particular s₋₁=i gives the
difference of the two reflected tritronquées in Corollary 2.4.
The proof below controls the correction *relative to its exponential
scale*, even if a ball for the base solution hides that difference.

## The base, uniformly for t ≥ T

In the rotated tritronquée variable s=it the correction H(s)=h(t)
satisfies H″+H′/s+H=4(1+H)/(25s²)−H²/2. This is the horizontal
Volterra construction of examples/oracles/tritronquee.jl, with a
simpler constant for a whole ray. In t take p=Σ hⱼ t^(−2j),
h₁=−4/25, hⱼ=[4(j−1)²−4/25]hⱼ₋₁−Σ hᵢ hⱼ₋ᵢ/2.
Stop at j=N≥1. Put m=2N+1. The residual starts at order m+1.
Let B be the sum of absolute residual coefficients weighted by T to
minus their order. Write P for the corresponding norm of p and
L=P+9/(100T²).

Multiply the error by √s and invert ∂²+1 along s+[0,∞) using sine.
On Re s≥0, |s|≥T, use the norm sup (|s|/T)^m |H−p|. For norm M,
the forcing before multiplication by √s is bounded by
(B+LM+M²/2)(T/|s|)^(m+1). The coefficient 9/100 is |4/25−1/4|
from differentiating √s. The integral operator contributes at most
2T, since |s+u|²≥|s|²+u² and the integral of
(1+v²)^(-(m+1/2)/2) on [0,∞) is ≤π/2. Take M=4TB and check
2T(L+M)<1/2. This proves contraction, and the same bound using cosine
controls the derivative by (1+1/(2T))M at T. The fixed point agrees
with the tritronquée on the positive s ray by its full power expansion
and Volterra uniqueness, hence up to and including s=it by continuation.

## The free parameter

Direct substitution, using (dt/dx)²=12√(x/6), gives

    f″−2f′ = (h−9/(100t²)) f + C √(6k/t) exp(−t) f²/2.

Require f→1. For the polynomial F=Σ fₙ t⁻ⁿ, f₀=1, cancel successively
orders 2 through J+1 in F″−2F′−(p−9/(100t²))F. The divisor for fₙ
is 2n. Let S bound the integral of the remaining polynomial residual
from T to infinity, integrating absolute coefficients. With W the
weighted coefficient norm of F set

    H₀ = MT/(m−1),      G = |C|√(6k/T) exp(−T)/2,
    A = H₀ + 9/(100T) + Σ |hⱼ| T^(1−2j)/(2j−1),
    D = S + H₀ W + G W².

The inverse with zero limit integrates against (1−exp(−2(s−t)))/2
from t to infinity. Thus the ball ‖f−F‖∞≤D is invariant and the map
contractive if A+2G(W+D)<1. The derivative kernel has modulus at most
one, giving ‖f′−F′‖∞≤2D. This also proves uniqueness with f→1 by
restriction to a sufficiently distant tail. All real powers here are
taken on the positive x axis.

## The left square-root family of PII

Take u″=2u³+zu+α and u∼√(−z/2) for z real negative. Write
r=−z, T=2√2 r^(3/2)/3. Let u₊,u₋ denote the two lateral solutions
with the pure power expansion through the neighbouring sectors and
measure the difference from their arithmetic mean on this ray,

    h = lim r^(1/4−3α/2) exp(T) (u−(u₊+u₋)/2).

The sign in this power matters. Inserting u=√(r/2)−α/(2r)+…
gives 6u²−r=2r−3√2 α/√r+… . The decaying variational solution thus
has a factor r^(3α/2) in addition to r^(−1/4) from its prefactor.
The mean need not itself solve PII.

For α outside the half-integers use [Kapaev, Theorems 4.2 and
4.3](https://arxiv.org/abs/nlin/0411009). His parameter is −α,
his sign σ=+1. Write kⱼ for his multipliers, on the same rays
(2j−1)π/6 as here. Conjugate his equations (2.2) and jumps (2.7)
by diag(−i,1). This takes −σ₂ to σ₁, −2u′σ₁ to the off-diagonal
entries ±2iu′, and leaves the formal exponential unchanged.
Consequently our three coefficients are (−ik₀,ik₁,−ik₂).
The square-root condition in the theorems is

    k₁=−i exp(iπα),    k₀=−1/k₁=−i exp(−iπα).

For the two lateral reference solutions k₂=−k₁ and k₂=k₀.
With K=2^(7/4−5α/2) π/Γ(1/2−α), their respective differences
u−u₊ and u−u₋ in the scale of the displayed limit tend to
−(k₂+k₁)/K and −(k₂−k₀)/K by (4.38) and (4.51). Both estimates
include the real negative ray. Averaging gives

    h=−(k₂+sin πα)/K,
    s=(−exp(−iπα), exp(iπα), i(sin πα+K h)).

This establishes the coefficient without fitting a constant. The
new functions evaluate the map and its inverse in balls. No tail
for the finite-radius numerical construction of the lateral atlas
is inferred from the asymptotic equivalences in those theorems.
