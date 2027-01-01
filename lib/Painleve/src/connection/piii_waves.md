# The four PIII equilibria

Assume $γδ≠0$. Choose $c^4=-δ/γ$, $ω=2\sqrt{-γc^2}$ and set
$t=ωz$, $A=α c/ω$, $B=β/(cω)$. Work initially on t positive.
The variable $r=q/c$ satisfies

$$r(r''+r'/t)-(r')^2=(Ar^3+Br)/t-(r^4-1)/4.$$

Write $r=1+ε W$, $ε=t^{-1/2}$, $V=W'$, $L=W''+W$,
$g=A+B$, $d=3A+B$, $k=A$. The polynomial identity is

$$
(1+εW)L=ε(g+V^2-W^2/2)+ε^2(dW-W^3)
 +ε^3(3kW^2-W^4/4-WV)+ε^4(kW^3-W/4).
$$

The leading two harmonics are $P e^{iφ}, Qe^{-iφ}$ with
$φ=t-b\log t$. The half-order coefficients at frequencies
2,0,−2 are $P^2/2,g+PQ,Q^2/2$. Thus the positive resonance
at order one is $(d-2g)P-2P^2Q$, so $b=d/2-g-PQ$.
The delayed matrix for the unknown resonances at integer order m is

    [2PQ−2im, 2P²; 2Q², 2PQ+2im]

of determinant $4m^2$. As in PI include the provisional half row
in calculating the inhomogeneous terms. All other bookkeeping,
including the shifts in products, is as in [PV](pv_waves.md).

## Remainder

Use the positive polynomials for W,V,L in pv_waves.md and absolute
coefficients of the identity above. Let a,v bound W,V respectively.
Put $s=1/\sqrt τ$ using the [contour](waves.md). For the residual
in the solved equation take the sum of omitted coefficients times
$τ/(1-sa)$, called $B_0$. As in PV the bound is
$B_0(T/u)^{(N-1)/2}/|ζ(u)|$ at contour parameter u.

The order-ε nonlinearity $G=g+V^2-W^2/2$ has a quadratic
normal form. Write the vector error as $(I+ε B)y$ with
$B=[W,0;V,W]$ evaluated on the truncated approximation. Then
$B'=[J,B]+L_1$ for free oscillator motion, where J is its rotation
generator and $L_1=[0,0;-W,2V]$. The defect consists of L in
the lower left. Set $M=a+v$ and require $sM<1$. The map and
inverse have norm bounds $E=1+sM$, $D=1/(1-sM)$.

With integral factor H of waves.md and weight $(u/T)^{(N-1)/2}$
take radius $ρ=4HDB_0$. Write the solved equation
$L=εG+ε^2 F$. The numerator of F begins with
$(d-g)W-W^3/2-WV^2$, the other two rows are unchanged,
and its denominator is $1+εW$. Let P and Q bound the numerator
and its derivative sum by absolute substitution at
$w=a+Eρ$, $r=v+Eρ$, and $|ε|≤s$. Require $l=1-sw>0$.
Then $Z=g+v^2+a^2/2+s(P/l+B_0)$ bounds the defect divided
by $|ε|$. As in [PI](pi_waves.md), the transformed correction
has Lipschitz bound in the weighted integral equation

$$2HD\left[(a+2v)M+sM/2+Z+E(Q/l+sP/l^2)+3E^2ρ/s\right].$$

The terms come from $L_1 B$, the derivative of ε, the defect of B,
the difference of F, and the quadratic remainder in G, respectively.
Require the bound below 1/2. Then contraction proves both errors
at T are at most $Eρ$. The local inverse uses the same
[centered-amplitude inclusion](wave_read.md) with $b=d/2-g-UV$.
