# The algebraic ray at the Hastings–McLeod transition

At multipliers (−1,1,0) the negative-real wave logarithm is singular.
Use the defining property of the
[Hastings–McLeod solution](https://ora.ox.ac.uk/objects/uuid%3A43b68d26-1aac-49a5-b4cb-caef829437a2):
it is positive on the whole real axis, with Airy coefficient 1 at
positive infinity (see also [DLMF §32.11(ii)](https://dlmf.nist.gov/32.11.ii)).
Only positivity and global regularity enter the bound below.

## A barrier without asymptotic data

Write $y(x)=q(-x)$, so $y''=(2y^2-x)y$. Fix $X≥12$ and on the
interval $|x-X|<2$ let $f=\cos(π(x-X)/4)$. Then

$$\sqrt{(X-3)/2}\ f≤y(x)≤\sqrt{(X+3)/2}/f.$$

Indeed the lower barrier u satisfies $u''/u≥2u^2-x$ since
$π^2/16<1$. The upper barrier v satisfies
$v''/v=(π^2/16)(2/f^2-1)≤2v^2-x$. Neither u/y nor y/v can
attain an interior maximum above 1 by the second derivative test,
and both vanish at the endpoints. Evaluating at the center gives
$\sqrt{1-3/X}≤y(X)/\sqrt{X/2}≤\sqrt{1+3/X}$.

## The tail including the decaying mode

Set $t=2\sqrt2 x^{3/2}/3$ and $y=\sqrt{x/2}\,W(t)$. Then

$$W''+W'/t-W/(9t^2)=(W^3-W)/2.$$

For an order N take $p=2N+2$, $T=\max(40,6p/5)$. Substitute
$P=1+H$, $H=\sum_{n=1}^N h_n (T/t)^{2n}$.
With $h_0=1$, the coefficient from the preceding row is
$(4(n-1)^2-1/9)h_{n-1}/T^2$. Subtract the coefficient of degree
n in $(3+H)H^2/2$ to obtain $h_n$. Sum the absolute residual
coefficients of degrees N+1 and above at T to obtain B. Thus
$|R(t)|≤B(T/t)^p$. Require $\sum |h_n|<1/100$ for the nonconstant
coefficients.

The error $e=W-P$ satisfies $e''+e'/t-ae=-R$ with
$a=(W^2+WP+P^2-1)/2+1/(9t^2)$. The preceding barriers give
$3/4≤a≤2$ and $|e(T)|≤1/4$. For $β=6/7$ and
$C=B/(3/4-(p/T)^2)$ set

$$E(t)=\tfrac14 e^{-β(t-T)}+C(T/t)^p.$$

Then $E''+E'/t-aE≤-B(T/t)^p$. Both e and E tend to zero.
The maximum principle applied to $±e-E$ gives $|e|≤E$.
This includes the undetermined decaying homogeneous solution.
Since $(te')'=t(ae-R)$ is integrable, $te'$ has a finite limit,
necessarily zero since e is bounded. Integration yields

$$|e'|≤\tfrac12 e^{-β(t-T)}(1/β+1/(tβ^2))
       +(2C+B)(T/t)^p\,t/(p-2).$$

Use $q'(-x)=-W/(2\sqrt{2x})-xW'$ for the final derivative.
All coefficient arithmetic and the two error terms use real balls.
