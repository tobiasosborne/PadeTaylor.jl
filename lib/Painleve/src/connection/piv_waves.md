# The two complex waves around −2z/3 in PIV

Put $m=-(α+1)/2$, $θ=\sqrt{-β/8}$. In the [spectral gauge](bounds.md)
let $h=2(a+θ)/q$. Then the two first-order equations are polynomial:

    q′ = q(q+2z+2h)−4θ,
    h′ = −h(h+2z+2q)+2(m+θ).

At $z=-x$ let $u=q-2x/3$, $v=h-2x/3$, $t=x^2/\sqrt3$.
Separate the two harmonics with $Z_±=(u±i(u+2v)/\sqrt3)/2$.
Writing $ε=t^{-1/2}$ and $c=3^{3/4}/2$ gives

$$\dot Z_σ=iσ Z_σ+ε(-iσ c Z_{-σ}^2+d_σ),\qquad
d_σ=3^{1/4}(4θ-2/3+iσ\,2α/\sqrt3)/4.$$

Thus no series division at a zero of q is needed. Take
$Z_+=P e^{iφ}$, $Z_-=Q e^{-iφ}$ to leading order,
$φ=t-b\log(6t)$. The half-order coefficients of the first component
at harmonics −2 and 0 are $c Q^2/3$ and $i d_+$, respectively.
The opposite component gives $c P^2/3$ and $-i d_-$. Therefore the
two order-one resonances vanish for $b=κ PQ$, $κ=2c^2/3=\sqrt3/2$.
The singular modes have frequencies σ in their respective components.
At each positive integer order m use the next half row provisionally
with the two unknown resonances zero. Their contributions one order
later have matrix

    [−m+ib, iκP²; −iκQ², −m−ib]

of determinant $m^2$. Solve and recompute the intermediate half row.
This is the same triangular ordering as for [PI](pi_waves.md).
The [Its–Kapaev sine convention](its.md) corresponds to
$P=-i\,\mathrm{amplitude}\,e^{i\,\mathrm{phase}}/2$ and $Q=\bar P$.

## Remainder

Use the [bent contour](waves.md) for positive T. Take $A_m$ as
the larger absolute harmonic sum of the two components at order m,
with the weights there. Put $A=\sum A_m$ and $λ=N-1/2$. For the
approximation p of the two components through integer order N, the
residual has norm at most $B_0(T/s)^λ/|ζ(s)|$ where

$$B_0=\sum_{m>N-1}(m+(2m+1)|b|) A_m+
 c\sqrt τ\sum_{j+k≥N} A_j A_k.$$

These are all the unbalanced derivative terms and products. To
eliminate the order $t^{-1/2}$ linearization L, write the vector error
as $(I+ε B)y$ with $B_{σ,-σ}=2c p_{-σ}/3$ and zero diagonal.
With $J=\operatorname{diag}(i,-i)$ the identity
$B'=[J,B]+L$ holds for the free motion of p, since
$L_{σ,-σ}=-2iσ c p_{-σ}$. The defect has norm at most
$2c |ε|(c A^2+\max |d_σ|+B_0/\sqrt τ)/3$.
Let $C=2c A/3$, require $C<\sqrt τ$, set
$D=1/(1-C/\sqrt τ)$, $E=1+C/\sqrt τ$. The map and inverse cost
at most E,D. As in PI, after multiplication by the inverse, the
linear correction to J has norm at most $D M/|t|$ where

$$M=2c A C+C/(2\sqrt τ)+2c(c A^2+\max |d_σ|+B_0/\sqrt τ)/3.$$

The diagonal kernel has norm at most $(s/u)^{|\Im b|}$ from s to u.
Use the factor H of waves.md and the same weighted norm. Take
$ρ=2HDB_0$ and require $HD(M+2c\sqrt τ E^2ρ)<1/2$.
Contraction gives simultaneous errors $Eρ$ in the two waves at T.
The polynomial equations propagate them to q and its derivative.
The proof treats P,Q as independent complex data. It does not by
itself express them in terms of the two spectral coordinates.

## The four rays

For $ω=i^j$ set $y(z)=q(ωz)/ω$. Then $y'=q'(ωz)$,
$y''=ωq''(ωz)$ and the equation for y has parameters
$(ω^2α,β)$ by $ω^4=1$. Apply the oscillator calculation to y
on the negative ray. Return the physical value multiplied by ω
and leave the derivative unchanged. Conversely rotate a physical
germ to y before the local inclusion. A marked spectral datum
always uses the original equation at the anchor, with the
rotation applied only at the distant germ.
