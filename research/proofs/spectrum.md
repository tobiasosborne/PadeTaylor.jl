# S1 · What follows if all the moments converge?

[Status and dependencies](../dag.md#s1) · [Conventions](../glossary.md) · [Original argument, p. 5](../2026-12-29/universality.pdf#page=5)

**Inputs.** Let $\Omega_N$ be positive matrices of trace one, in possibly
different dimensions. Let $\omega$ be the trace-class thermal density
operator of `circle`. Assume `moments` holds for every fixed positive
integer. Use `pole` for the determinants and logarithmic derivatives.
No identification between the Hilbert spaces is given.

**Output.** $D_N$ converges locally uniformly to $D$ on $\mathbb C$,
and $\mathcal F_N$ converges locally uniformly to $\mathcal F$ off the
zeros of $D$. The distinct poles $z_\alpha$ of the limit satisfy

$$
\Delta_\alpha=(2\pi)^{-1}\log\lvert z_\alpha/z_0\rvert,\qquad
g_\alpha=\operatorname*{Res}_{z=z_\alpha}\mathcal F(z),
$$

where $z_0$ is the pole of smallest modulus.

**⟨1⟩1.** For any of these density operators $P$,
$\det(I+zP)$ is entire and bounded in modulus by $e^{|z|}$.

**Proof.** The product over nonzero eigenvalues $p_j$ counted with
multiplicity converges locally uniformly since $\sum_j p_j=1$.
Use $|1+zp_j|\le e^{|z|p_j}$ term by term.

**⟨1⟩2.** $D_N\to D$ locally uniformly on the open unit disc.

**Proof.** Take the logarithm zero at the origin. On $|z|\le r<1$ the
series $\sum_{m\ge1}(-1)^{m-1}z^m\operatorname{Tr}(P^m)/m$ represents
this logarithm by ⟨1⟩1 and the scalar series. The summable majorant
$r^m/m$ is independent of $N$. Use `moments` on each term, then exponentiate.

**⟨1⟩3.** Convergence of determinants extends locally uniformly to the plane.

**Proof.** By ⟨1⟩1 and Montel's theorem every subsequence has a locally
uniformly converging further subsequence. Its limit is $D$ by ⟨1⟩2 and
the identity theorem. A subsequence staying a fixed uniform distance
away on some compact set would contradict this conclusion.

**⟨1⟩4.** $\mathcal F_N\to\mathcal F$ locally uniformly off the zeros of $D$.

**Proof.** Cauchy's formula applied to ⟨1⟩3 gives local uniform convergence
of derivatives. On a compact set avoiding the zeros, $|D|$ has a positive
minimum. Hence the denominators are eventually bounded away from zero.

**⟨1⟩5.** The distinct zeros of $D$ are $z_\alpha=-1/p_\alpha$ with
orders $g_\alpha$, where $p_\alpha=e^{-2\pi(\Delta_\alpha-c/12)}/Z(i)$.

**Proof.** Combine `circle` and the product in ⟨1⟩1. The tail of the product
is nonzero away from its factors' zeros by absolute convergence of the
logarithms there. Equal eigenvalues contribute their multiplicity.

**⟨1⟩QED.** By ⟨1⟩5 the simple poles of the logarithmic derivative have
residues $g_\alpha$. The largest eigenvalue belongs to the unique vacuum
at dimension zero, so taking the ratio cancels the vacuum normalization.
Together with ⟨1⟩3–4 this proves the output.

## Boundary of the claim

No implication for a fixed finite set of noisy moments has been proved.
In particular, this argument assumes the limits. It supplies no estimate
that would establish them in a spin chain.
