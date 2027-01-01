# A computable tail for the Fourier sum of conformal blocks

This bound is for the partition sums themselves. It does not use a
solution of a differential equation. Use [Gamayun, Iorgov and Lisovyy,
§4](https://arxiv.org/abs/1302.1832), equations (4.1–4), (4.13–16),
(4.17–20), with masses a=(θₜ±θ₀,θ₁±θ∞) for VI, (θₜ±θ₀,θ∗) for V
and (θ∗,θ⋆) for III′₁. These are **half** the local PVI exponents used
in PadeTaylor. Divide τ by C(σ) and remove the elementary prefactor.
The resulting series is

    Σₙ C(σ+n)/C(σ) vⁿ t^(n²) Σ_{λ,μ} W(λ,μ;σ+n) t^N,
    v = s exp(2σ log t),     N=|λ|+|μ|.

Use |Re σ|<1/2, 2σ nonintegral, C(σ) nonzero and s nonzero. The
weight for a box (i,j) of λ is the product over a of a+σ+n+i−j,
divided by the squared hook and the square of
λ′ⱼ+μᵢ−i−j+1+2σ+2n. Multiply also over μ, swapping partitions
and negating σ+n.

## A partition estimate uniform in the Fourier index

Choose an integer B≥1 above every |a|+|σ| and 0<δ≤min(1,dist(2σ,ℤ)).
Split each diagram at the diagonal. Group j≥i by row and i>j by
column. In each group of length m the absolute contents are either
0,…,m−1 or 1,…,m. The hook lengths are distinct positive integers.
The mixed hooks are a translate of *distinct* integers, since in each
direction their integer parts strictly decrease. In increasing order
of modulus the first is at least δ and the r-th at least (r−1)/2.
Consequently their product is at least δ(m−1)!/2^(m−1).
For each numerator mass the product is at most

    ∏_{j=1}^m (j+B+|n|) ≤ m! 2^(m+B+|n|),

for an **integer** B by the ordinary binomial theorem. Pad to four
masses by factors ≥1. The group thus contributes at most
2^(8m+4B+4|n|) δ^(−2), using m²≤4^m.

There are at most 2(√|λ|+√|μ|) ≤ 3√N groups, by counting diagonal
boxes. There are at most 4^N pairs of partitions of total size N,
by bounding partitions by ordered compositions (including the empty
one). Using 12|n|√N ≤ 6n²+6N gives

    Σ_{|λ|+|μ|=N}|W| ≤ 2^(6n²) K^N,    K=2^(16+12B) δ^(−6).

## The Barnes quotients

For positive shifts put x=σ+j. By the functional equation of Barnes G,

    r(x) = C(x+1)/C(x)
         = Γ(−1−2x)Γ(−2x) / (Γ(1+2x)Γ(2+2x))
           × ∏ₐ Γ(1+a+x)/Γ(a−x).

Negative shifts use −σ by symmetry. The ratio r(x+1)/r(x) is the
product of (1+a+x)(a−x−1) divided by
(1+2x)²(2+2x)⁴(3+2x)². Hence its absolute value is at most
M=((1+B)/(1−2|Re σ|))⁸, since each denominator factor dominates
(j+1)(1−2|Re σ|). This recurrence remains meaningful after a
numerator zero, without taking a ratio of two zeros.

Write R≥max(|r(σ)|,|r(−σ)|), Z=R max(|v|,1/|v|)/√M,
P=K|t| and Q=64√M |t|. Each absolute (n,N) sum is bounded by

    P^N Q^(n²) Z^|n|.

Require P,Q<1. For a rectangle |n|≤l, N≤d the omitted partition
degrees within the Fourier range contribute at most

    (1+2Σ_{j=1}^l Q^(j²) Z^j) P^(d+1)/(1−P).

All remaining modes contribute at most
2 Q^((l+1)²) Z^(l+1) / ((1−P)(1−Q^(2l+3) Z)), provided the last
denominator is positive. This proves absolute convergence with
explicit tails near zero on each lift. The bound is deliberately
conservative. The two-power chart of critical.md has much wider reach.
No identification of the Fourier parameter s with a particular germ
is required for this estimate.
