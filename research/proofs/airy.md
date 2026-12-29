# A1 · Why does an Airy level count equal a pole count?

[Status and dependencies](../dag.md#a1) · [Conventions and source locators](../glossary.md) · [Original argument, p. 2](../2026-12-29/universality.pdf#page=2)

**Inputs.** Use the free number-conserving front of ER, the occupation
formula PE and `edge`. Assume the Airy compression is a positive trace-class
contraction with nonzero occupations strictly below one at finite real cuts.
Fix $E,s\in\mathbb R$. Write $a=1+e^E$, $D(x)=\det(I-aK_x)$.
Use TW and BE for the analytic determinant and the meromorphic identity
$q_E^2=-\partial_x^2\log D(x)$ off its zeros, continued from positive infinity.

**Output.** The number of $\epsilon_j(s)<E$, with multiplicity, is the
number of distinct real poles of $q_E$ in $(s,\infty)$.

**⟨1⟩1.** The ordered eigenvalues $\lambda_j(x)$ decrease weakly as $x$
increases, are locally Lipschitz and tend to zero at positive infinity.

> **⟨2⟩1.** Each ordered eigenvalue decreases weakly.
>
> **Proof.** The min–max principle applies to compressions to the nested
> half-lines, identifying the smaller space by extension by zero.
>
> **⟨2⟩2.** In translated coordinates on $L^2([0,\infty))$, for $x<y$,
> the difference between the two operators is the integral from $x$ to
> $y$ of rank-one operators with vectors $u\mapsto\operatorname{Ai}(u+t)$.
>
> **Proof.** Change the integration variable in `edge` by the cut position.
> The trace norm of each integrand is the squared norm of its vector and
> is bounded on compact $t$-intervals by its value at the left endpoint.
>
> **⟨2⟩QED.** By ⟨2⟩2 the operators vary locally Lipschitzly in trace
> norm, which bounds the change in each eigenvalue by min–max. The trace
> is the integral of the same squared norms from $x$ to infinity. Its
> tail tends to zero by trace finiteness. Combine with ⟨2⟩1.

**⟨1⟩2.** A real zero of $D$ is simple and is a pole of $q_E$. Conversely
every real pole gives a zero.

**Proof.** By ⟨1⟩1 the determinant tends to one at positive infinity. Its
zeros are isolated. A zero of order $r$ at $p$ gives principal part
$r/(x-p)^2$ for $q_E^2$ by TW and BE. The simple pole of $q_E$ has
residue $u$ satisfying $2u=2u^3$ by the differential equation, so
$r=u^2=1$. At a point with nonzero determinant the log derivative is
regular.

**⟨1⟩3.** Exactly one ordered eigenvalue equals $1/a$ at each real zero.

**Proof.** Use the trace-class product and ⟨1⟩1. Two simultaneous zero
factors would make the determinant $O(|x-p|^2)$, since each factor is
locally Lipschitz and the remaining product is bounded in modulus by
$\exp(a\operatorname{Tr}K_x)$. This contradicts ⟨1⟩2.

**⟨1⟩QED.** PE gives $\epsilon_j(s)<E$ exactly when $\lambda_j(s)>1/a$.
Each such eigenvalue reaches the threshold to the right by ⟨1⟩1.
There cannot be two such positions for the same index, since a plateau
would contradict isolation of zeros. The same argument excludes a later
crossing from equality at the cut. Use ⟨1⟩2 and ⟨1⟩3 for the bijection.
