# The two complex PI waves

## The quadratic oscillator

Write $a=\sqrt{x/6}$, $w=\sqrt{12a}$, $t=4wx/5$, and
$q(-x)=-a+w^{-1/2}W(t)$. With $χ=\sqrt{6/5}$ the equation becomes

$$W''+W=χt^{-1/2}W^2-9W/(100t^2)-\sqrt{30}/(75t^{3/2}).$$

Take the same half-order rows as in [the PII waves](waves.md).
Start with $P e^{iφ}+Qe^{-iφ}$, $φ=t-b\log t$, $b=2PQ$.
The half row has coefficients $χ(-P^2/3,2PQ,-Q^2/3)$ in descending
harmonic order. The resonances in the order-one quadratic forcing
are therefore $4P^2Q,4Q^2P$. This gives the stated b. For the later
resonances differentiate this cubic pair with respect to the two
amplitudes: the unknown integer row also enters the next half row.
Subtracting the derivative of the cubic pair from the phase terms
gives exactly the delayed two-by-two matrix in waves.md. The code
computes that intermediate half row once with the unknowns zero,
then recomputes it with the solved coefficients. The other changes
to the recurrence are the quadratic product one half order earlier,
the coefficient 9/100, and the constant at order 3/2.

## A normal form for a rigorous tail

Use the translated contour and symbols of waves.md, including S,
τ, r, H, $M_m$, $A_m$. Let N be the last (integer) order.
For the finite approximation p put

$$A=\sum A_m,\qquad V=\sum (2m+1+M_m/τ)A_m.$$

They bound $|p|,|p'|$. In the residual estimate take $λ=N-1/2$.
In $B_0$ replace 5/36 by 9/100 and the cubic sum by
$χ\sqrt τ\sum_{j+k≥N} A_j A_k$. Indeed the first missing
product has order $N+1/2$. This gives
$|R|≤B_0(S/s)^λ/(rs)$ as before.

A direct absolute bound on the linearized quadratic term would cost
the integral of $s^{-1/2}$ at infinity. Instead write the vector error

$$e=(W-p,W'-p')^t=(I+εB)y,\qquad ε=t^{-1/2},\quad
B=\tfrac{2χ}3\begin{pmatrix}p&2p'\\-p'&-p\end{pmatrix}.$$

Let J generate the free oscillator, $J_{12}=1$, $J_{21}=-1$,
and let L have sole entry $L_{21}=2χp$. The identity
$B'=[J,B]+L$ holds when $p''=-p$. In general the defect in
this identity has infinity norm at most $4χ|p''+p|/3$. With
$C=2χ(A+2V)/3$, $D=(1-C/\sqrt τ)^{-1}$ and $E=1+C/\sqrt τ$
require $C<\sqrt τ$. The map and inverse have norms at most E,D.
We have $|p''+p|≤|ε|F$ where

$$F=χ A^2+9A/(100τ^{3/2})+\sqrt{30}/(75τ)+B_0/\sqrt τ$$

using the row bounds (for the residual use each omitted monomial
with its actual $|t|^{-1}$ factor). The transformed equation
$y'=Jy+\cdots$ has, before left multiplication by the inverse,

* linear terms $ε^2 LB$, the potential times the map, $-ε' B$,
  and $-ε$ times the defect above. Together these are at most
  $M/|t|$ in operator norm where
  $M=2χAC+9E/(100τ)+C/(2\sqrt τ)+4χ F/3$.
* quadratic norm at most $χ |ε| E^2\|y\|^2$ and source at most $|R|$.

The rotation kernel in infinity norm costs at most twice the scalar
kernel bound. Take radius $ρ=4HDB_0$ in the same weighted norm as
before. The Lipschitz bound is $2HD(M+2χ\sqrt τ E^2ρ)$ because
$λ≥1/2$. Require it below 1/2. Then contraction gives a simultaneous
error bound $Eρ$ at the evaluation point for W and its derivative.

## The two shears at the double point

Use the PI system of [bounds.md](bounds.md). Initially take
$Q=\bar P$. Set $h=1/(a\sqrt w)$, $μ=λ/a$, $F=W$,
$G=q'/\sqrt w$, $u=q/a=-1+hF$. After removing
$\operatorname{diag}(a^{1/4},a^{-1/4})$, the spectral matrix in μ is

    [−G/h,       (μ²+uμ−3+u²)/(√3 h²)]
    [(μ−u)/(√3 h²),                G/h].

Its eigenvalue squared is
$(μ+1)^2(μ-2)/(3h^4)+(F^2+G^2-hF^3/3)/h^2$.
The second numerator is $2b+O(h)$ by the first row. Put
$s=\sqrt{μ-2}$ near $i\sqrt3$, and remove the frame
$C=[\sqrt s,\sqrt s;1/\sqrt s,-1/\sqrt s]$.
The integrated outer phase, normalized at infinity, is

$$L=\tfrac45 a^{5/2}s^3(μ+3)-ib\log\frac{s-i\sqrt3}{s+i\sqrt3}.$$

The first term expands as $4λ^{5/2}/5-x\sqrt λ+o(1)$.
Use the level curves of its real part through μ=−1. In the s plane
these are the vertical ray upwards from $i\sqrt3$ and the two
branches $s=X+iY$ with

$$10Y^2=10X^2+15+\sqrt{80X^4+200X^2+225}.$$

In μ they go to infinity at angles $π,3π/5,7π/5$. They stay away
from the simple turning point. Use the middle angle π for columns
2 and 3, the other two for columns 1 and 4 respectively.

For completeness the frame derivative contributes
$-σ_1/(4(μ-2))$ to the transformed matrix. The other off-diagonals
are $O(\sqrt{1+|μ|}/h)$ by substitution. Thus this derivative
changes the squared eigenvalue by $O(1/(h\sqrt{1+|μ|}))$.
Outside $|μ+1|<Rh$ the square-root expansion differs from $L'$
by at most a constant times
$h/|(μ+1)s|+h^2/|(μ+1)s|^3$, with integral
$O(h|\log h|+R^{-2})$. The eigenvector correction after C is
$O(h/|μ+1|)$, with derivative $O(h/|μ+1|^2)$ as in waves.md.
Both outer exponentials are bounded on these curves. This gives
the same $O(1/R+h|\log h|)$ matching error on all three paths.

At $l=-(μ+1)/h$ the limiting matrix before C is

    [G, −√3(l−F); (l+F)/√3, −G].

Conjugate by $C(i\sqrt3)$ and interchange the two rows of the
new dependent variable. The diagonal is now $(-il,il)$ and the
off-diagonals are $G-iF,G+iF$. The first diagonal normalization
at the saddle is $D e^{-il^2/2}l^{ib}$ with
$D=e^{it/2}(h/12)^{ib}$. Since $h^2 t=24/5$, removing the constant
diagonal as in waves.md gives the Weber system with

$$U=-2i P\,30^{ib},\qquad V=2i Q\,30^{-ib}.$$

Columns 1 through 4 correspond in order to Weber columns −1
through 2. Passing first to the limit at fixed R and then letting
R grow is justified by the same bounded Weber bases on the three
limiting segments. The two shears $a_2,a_3$ are therefore

$$a_2=2i\sqrtπ P\,e^{-πb/2+iψ}/Γ(1+ib),\qquad
a_3=2i\sqrtπ Q\,e^{-πb/2-iψ}/Γ(1-ib),\qquad ψ=b\log60+π/4.$$

The product is $e^{-2π b}-1$. The holomorphic contour argument
of waves.md extends the identities to independent complex P,Q
in the open logarithm strip. In comparing two sufficiently distant
tails, use the normal form above for their difference.

These adjacent shears determine the other three by the five-column
relation $1+a_j a_{j+1}=-i a_{j+3}$ whenever $1+a_2 a_3≠0$.
With equal jumps the quotient of two canonical matrices is entire.
It is bounded at infinity: the $O(λ^{-1/2})$ normalized error
is conjugated by the frame of growth $λ^{1/4}$. Its limit can
only be upper unitriangular. Such a constant gauge preserves the
lower left entry $2(λ-q)$, hence q, and then the diagonal forces
the gauge to be trivial. Finally $ω^2 q(ω z)$ with $ω^5=1$ sends
the spectral coordinate to $λ/ω^2$, shifting ray indices by twice
the negative rotation index.
