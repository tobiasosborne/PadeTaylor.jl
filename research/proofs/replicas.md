# R1 · What is the rectangular overlap?

[Status and dependencies](../dag.md#r1) · [Conventions](../glossary.md) · [Original argument, p. 3](../2026-12-29/universality.pdf#page=3)

**Inputs.** Let $A,B,C$ label finite-dimensional complex spin Hilbert
spaces with fixed orthonormal bases, and let $\psi_N$ be a unit vector
in their tensor product. Suppress $N$ in its components. Use the
`replica`, `rectangle` and `operator` definitions. Take $m\ge1$ integral.

**Output.** $W_4=\operatorname{Tr}X^4>0$ and
$W_{4m}/W_4^m=\operatorname{Tr}\Omega_N^m$.

**⟨1⟩1.** With $a,b$ dummy indices in $B$, $e$ in $C$ and $t$ in $A$,

$$
F_{hu,vw}=\sum_{t,a,b,e}
\overline{\psi_{hae}}\,\psi_{tav}
\overline{\psi_{tbw}}\,\psi_{ube}.
$$

**Proof.** By `operator`, $X_{hv,te}=(\rho_{AC})_{tv,he}
=\sum_a\psi_{tav}\overline{\psi_{hae}}$. Multiply by
$X_{te,uw}=\sum_b\psi_{ube}\overline{\psi_{tbw}}$ and sum over $t,e$.

**⟨1⟩2.** For a fixed $j$, the four copies indexed by $(j,k)$ give
the matrix element $(F^\dagger F)_{xy,vw}$, with incoming pair
$(x,y)=(c_{j-1,0},c_{j,2})$ and outgoing pair
$(v,w)=(c_{j,0},c_{j+1,2})$. The indices $j$ are cyclic.

> **⟨2⟩1.** The four factors, in order $k=0,1,2,3$, are
>
> $$
> \begin{aligned}
> &\psi_{tav}\overline{\psi_{tbw}},&
> &\psi_{ube}\overline{\psi_{ucf}},\\
> &\psi_{rcy}\overline{\psi_{rdx}},&
> &\psi_{hdf}\overline{\psi_{hae}} .
> \end{aligned}
> $$
>
> **Proof.** Write $(t,u,r,h)$ for the four $A$ labels, $(a,b,c,d)$ for
> the $B$ labels and $(v,e,y,f)$ for the $C$ labels of the kets. Substitute
> the three `rectangle` permutations into the bra of `replica`.
>
> **⟨2⟩2.** At fixed $h,u,x,y,v,w$ summing over the other internal labels
> gives $\overline{F_{hu,xy}}F_{hu,vw}$.
>
> **Proof.** In ⟨2⟩1 group the factors involving $t,a,b,e$ as in
> ⟨1⟩1. Those involving $r,d,c,f$ give its conjugate with $v,w$
> replaced by $x,y$.
>
> **⟨2⟩QED.** Sum ⟨2⟩2 over $h,u$ to obtain the stated matrix element.

**⟨1⟩3.** $W_{4m}=\operatorname{Tr}[(F^\dagger F)^m]$.

**Proof.** The outgoing pair in ⟨1⟩2 is exactly the next incoming pair.
Sum the product over these pairs with cyclic closure, including when
$m=1$ and the indices on both ends coincide.

**⟨1⟩4.** $\operatorname{Tr}(F^\dagger F)=\operatorname{Tr}X^4>0$.

**Proof.** Rearranging entries preserves the squared Hilbert–Schmidt norm.
$X$ is Hermitian and has trace one by partial transposition of a density
matrix. Hence $X^2$ is nonzero and its squared norm is $\operatorname{Tr}X^4$.

**⟨1⟩QED.** Apply ⟨1⟩3 at $m=1$, then divide its general identity by
the $m$th power of ⟨1⟩4 and use `operator`.
