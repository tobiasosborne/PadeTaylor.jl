# Extending the critical chart to the sheet atlas

Use the local variables of [the power series](critical.md). Set
$ζ=\log t$, $a=A\exp(ρζ)$ and $f=X/a$. Then $f'/f=V$ and
$f''=f'^2/f + fG$, with $X=af$, $Y=t/X$ in the same rational
right hand side $G=DV$. At the inner end $f$ tends to 1. Its
continuation across the annulus is meromorphic, even through poles,
and no logarithm of the dependent variable is taken. In V keep X
separately so forming and then subtracting 1 cannot lose the seed.
In all three equations use $tq'$ to compute $f'$.

For a strip $|\Im ζ|≤h$, $\Re ζ≤-D$, the absolute values of the
two initial monomials are bounded by

$$|A|e^{b-D\Re ρ},\qquad |A|^{-1}e^{b-D(1-\Re ρ)},\qquad b=h|\Im ρ|.$$

Choose D by testing these bounds in the majorant with scale 4096.
This proves convergence everywhere beyond the inner edge. The finite
rectangle starting at that edge is covered by ordinary Padé charts
of f in ζ. Repeated turns use the same rectangle and the same sheet
of the logarithm on either side of the join.

For a value at unit scale let $u=(p,q)$ represent the computed
projective point, $w=(-\bar q,\bar p)$. After rescaling, any point
within chordal error ε has a representative $v=cu+dw$ where
$|c|^2+|d|^2=1$, $|d|≤ε$. For the matrix $M=((a,b),(0,1))$
of any final affine transformation (including $q=zQ$ at infinity),
write $R=\|Mu\|$, $S=\|Mw\|$. Taking a wedge product gives

$$\chi(Mu,Mv)\le
\frac{|a|\, ε\, \|u\|^2}{R(R\sqrt{1-ε^2}-ε S)}.$$

Use 1 when the denominator cannot be proved positive. Add the
chordal distance incurred rounding the output pair. This propagation
works at poles. The bound is conditional on the atlas estimate in f,
with the same convention as the bulk sheets for rounded coordinates
and equation coefficients. Only the inner power series has an Arb
truncation proof. For a germ, propagate both component errors through
the ordinary chain rule with ball arithmetic.
