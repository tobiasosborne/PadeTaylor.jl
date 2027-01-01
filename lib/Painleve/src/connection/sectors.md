# A vanishing shear opens a full decay sector

In the two-wave charts of [I](pi_waves.md) and [II](waves.md),
a vanishing amplitude gives b=0. All row harmonics then lie on one
side of zero, by induction in the product and resonance recurrences.
Choose the side where the retained exponential has modulus at most one.
Translation by a positive real number preserves the modulus of every
harmonic, even when the imaginary part of the argument grows linearly
with its modulus.

Here is a version of the remainder test uniform up to the imaginary
axis in oscillator time. Use the horizontal line T+u, u≥0. Put

    S=|T|,  r²=1+min(Re T,0)/S,  τ=rS,  d(u)=√(S²+u²).

Require r>0 and λ>1. Then |T+u|≥r d(u) by 2Su≤S²+u².
Replace the weights (S/s)^m in both proofs by (S/d(u))^m.
In particular the residual is bounded by
B₀ (S/d(u))^λ / (r d(u)). The sine and cosine kernels have norm at
most one. Since d(u+v)²≥d(u)²+v² for v≥0, the weighted integral bound is

    H ≤ ∫₀^∞ (1+w²)^(-(λ+1)/2) dw / r ≤ √(π/(2(λ−1))) / r.

Indeed w=tan θ gives cos(θ)^(λ−1) and log cos θ≤−θ²/2.
All remaining estimates are pointwise, including the quadratic normal
form, so this substitution proves the same enclosure. On the common
end of the horizontal line the original and modified norms are
equivalent, hence uniqueness there identifies the solutions. The small
extension into Re T<0 lets a ball straddle the axis.

For I the marking with s₀=0 is shared by the waves at rotations +1
and −1. In x=−z the upper half of |arg x|≤2π/5 uses rotation +1,
which kills the growing positive harmonic. The lower half uses −1.
For II, s₂=0 in zero-based numbering. In x=z the upper half of
|arg x|≤π/3 uses rotation −1 and the lower half +1. The two
expressions agree on the centre by the spectral identification and
uniqueness in the wave proofs (for II take α=0 or 2α nonintegral).
Rotate the entire marking to get the other sectors. These statements
take compatible Stokes data as input, with an exact vanishing shear.
At a resonance without uniqueness each successful tail still constructs
a solution. As with the original waves the finite order tests can
reject a point. Generic data with both waves nonzero do not have this
bounded-harmonic estimate in the sector interior.
