# The PV oscillator at infinity

Use $ω=\sqrt{-δ/2}≠0$, $t=ωz$, $u=(q+1)/(q-1)=t^{-1/2}W$.
This is the oscillatory end around q=−1. Set $ε=t^{-1/2}$,
$V=W'$, $L=W''+W$, $g=γ/(2ω)$, $d=2(α+β)$ and
$k=4(α-β)-1/4$. Direct substitution gives the polynomial identity

$$
(1-ε^2W^2)L=εg+ε^2(W^3-WV^2)+ε^3(d-2gW^2)
  + ε^4(W^2V-W^5+kW)+ε^5(gW^4+dW^2).
$$

For example, the kinetic term after the Möbius map is
$-u u'^2/(1-u^2)$. The last term of the square
$-ε^2 W(V-ε^2 W/2)^2$ cancels the last term of the potential
$-ε^4 W(1-ε^2 W^2)/4$.

Take the first row $P e^{iφ}+Qe^{-iφ}$ with $φ=t-b\log t$.
The half row is constant g. The first two resonances in $W^3-WV^2$
are $2P^2Q,2Q^2P$, so $b=PQ$. Use the half rows of
[waves.md](waves.md). For row n (order $n/2$) evaluate V,L by
the same two derivative rules. The nonresonant entries follow
immediately. The two resonances of an integer order m are determined
one full order later by the matrix

    [−2b−2im, −2P²; −2Q², −2b+2im]

of determinant $4m^2$. The term $W^2L$ does not change this matrix
because the leading L and its variation in a resonant harmonic vanish.
No intermediate half row is needed here. Store the products with a
shift of n+1 in the Fourier index. When a product of l rows occurs
with a factor $ε^j$, multiply its polynomial by $Z^{j+1-l}$.

## Tail

Use the bent contour of waves.md with $T>0$. Form positive polynomial
majorants in the half order. For W the coefficient n is the sum of
the harmonic magnitudes at T times the contour factor
$\exp(|k|κ)$, scaled by $τ^{-n/2}$ instead of $T^{-n/2}$.
For V and L distribute the derivative terms from each row also to
n+2 and n+4, with one additional factor $1/τ$ per full order.
Evaluate the displayed polynomial residual with absolute coefficients
and $ε$ represented by the degree-one monomial divided by $\sqrt τ$.
Keep only degrees larger than the last computed N, as the lower
orders cancel identically. Multiply the sum by τ to obtain B.
Then the residual is bounded by $B(T/s)^{(N-1)/2}/(rs)$.
The exponent $(N-1)/2$ plays the role of λ in the contour integral.

Let A and C bound W,V from the same positive sums. Divide B by
$1-A^2/τ$, required positive, to get the residual bound for the
solved equation. The rotation matrix costs at most twice the scalar
kernel estimate. With H as in waves.md take
$ρ=4HB/(1-A^2/τ)$ in the weighted infinity norm on both components.
For the Lipschitz bound write the solved right side as
$εg+ε^2 F(W,V,ε)$. The numerator of F has the term
$ε(d-gW^2)$ in place of $ε(d-2gW^2)$ because g was taken out.
Bound its absolute coefficients and both partial derivatives at
$A+ρ,C+ρ,τ^{-1/2}$. Divide by the remaining denominator and include
its derivative by the quotient rule. Calling this derivative sum M,
require $2HM<1/2$. This gives the contraction and hence both
enclosures. Only then undo the change of dependent variable.

For the local inverse with δ negative and z positive use the
[centered-amplitude test](wave_read.md) with $b=UV$. The target
oscillator coordinates come from $W=\sqrt t(q+1)/(q-1)$,
$V=W/(2t)-2\sqrt t\,q'/(ω(q-1)^2)$. This inverse needs an
ordinary germ away from q=1.
