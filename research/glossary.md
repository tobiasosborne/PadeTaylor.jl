# Notation, definitions and sources

Generated from [notation](db/notation.toml), [definitions](db/definitions.toml)
and [sources](db/sources.toml). See [claims and dependencies](dag.md).

## Symbols

| ID | Symbol | Meaning |
|---|---|---|
| `airy` | $K_s$ | Positive trace-class Airy compression on $L^2([s,\infty))$ for real $s$ |
| `level` | $\epsilon_j(s)$ | Real single-particle entanglement energy at a scaled cut |
| `painleve` | $q_E$ | Meromorphic solution of Painlevé II at real threshold $E$ |
| `state` | $\psi_N$ | Unit vector in the finite spin Hilbert space of a ring of $N$ sites |
| `arcs` | $A,B,C$ | Three consecutive nonempty arcs partitioning that ring |
| `copies` | $n$ | Positive integer number of replicas |
| `moment` | $m$ | Positive integer moment order, with $n=4m$ in the rectangular experiment |
| `permutations` | $\sigma_A,\sigma_B,\sigma_C$ | Independent permutations of the $n$ copies |
| `overlap` | $W$ | Complex scalar obtained by contracting the permuted copies |
| `transpose` | $X$ | Hermitian operator on the tensor product of arcs $A$ and $C$ |
| `realignment` | $F$ | Matrix with paired $A$ indices on rows and paired $C$ indices on columns |
| `density` | $\Omega_N$ | Positive matrix of trace one on the doubled $C$ index space |
| `torus` | $Z(\tau)$ | Torus partition function, with dependence on $\bar\tau$ implicit |
| `hamiltonian` | $H$ | Self-adjoint generator of dimensionless cylinder time in the continuum |
| `thermal` | $\omega$ | Positive trace-class thermal density operator on the continuum Hilbert space |
| `determinant` | $D_N(z)$ | Entire scalar determinant in the dimensionless complex variable $z$ |
| `resolvent` | $\mathcal F_N(z)$ | Meromorphic logarithmic derivative, written $F_N$ on page 5 of the snapshot |
| `dimension` | $\Delta_\alpha$ | Distinct total scaling dimension, including descendants |
| `multiplicity` | $g_\alpha$ | Finite positive integer multiplicity at a distinct dimension |
| `charged` | $Z_n(\zeta)$ | Charged moment with complex fugacity $\zeta$, distinct from the torus partition function |

## edge

**Airy edge** · $K_s$, $\epsilon_j(s)$, $q_E$

The kernel is $\int_0^\infty \operatorname{Ai}(x+r)\operatorname{Ai}(y+r)\,dr$. For a nontrivial occupation $\lambda_j(s)$ put $\epsilon_j(s)=\log((1-\lambda_j)/\lambda_j)$. Use $q_E''=xq_E+2q_E^3$ with $q_E(x)\sim\sqrt{1+e^E}\operatorname{Ai}(x)$ at positive infinity.

## replica

**Replica overlap** · $\psi_N$, $A,B,C$, $n$, $\sigma_A,\sigma_B,\sigma_C$, $W$

Sum over every repeated site-block index in $\prod_{j=1}^n \psi_{a_j b_j c_j}\overline{\psi_{a_{\sigma_A(j)} b_{\sigma_B(j)} c_{\sigma_C(j)}}}$. Each permutation specifies the ket indices appearing in bra copy $j$. Products of permutations act rightmost first.

## rectangle

**Rectangular experiment** · $m$, $\sigma_A,\sigma_B,\sigma_C$, $W$

Label copies by $(j,k)\in\mathbb Z/m\times\mathbb Z/4$. Leave $A$ fixed, set $\sigma_B(j,k)=(j,k+1)$ and $\sigma_C(j,k)=(j+\delta_k,k+2)$ for $\delta=(1,0,-1,0)$. Write $W_{4m}$ for the overlap. In the skew diagnostic replace $\delta$ by $(1,b,-1,-b)$ at $b=1$.

## operator

**Three-arc operator** · $\psi_N$, $A,B,C$, $X$, $F$, $\Omega_N$

Take $\rho_{AC}=\operatorname{Tr}_B(\psi_N\psi_N^\dagger)$ and the ordinary spin partial transpose $X=\rho_{AC}^{T_A}$. Realign its square by $F_{hu,vw}=(X^2)_{hv,uw}$. Then $\Omega_N=F^\dagger F/\operatorname{Tr}(F^\dagger F)$.

## circle

**Continuum convention** · $Z(\tau)$, $H$, $\omega$, $\Delta_\alpha$, $g_\alpha$

Use a unitary bosonic two-dimensional CFT with $c_L=c_R=c$, unique vacuum, discrete spectrum of finite multiplicities and finite heat traces at all positive times. Take $H=L_0+\bar L_0-c/12$, $Z(iy)=\operatorname{Tr}e^{-2\pi yH}$ for $y>0$ and $\omega=e^{-2\pi H}/Z(i)$. The vacuum has $\Delta_0=0$.

## moments

**Thermal moment hypothesis** · $m$, $\Omega_N$, $\omega$, $Z(\tau)$

For every fixed integer $m\ge1$ and fixed positive arc fractions, $\operatorname{Tr}\Omega_N^m$ tends to $\operatorname{Tr}\omega^m=Z(im)/Z(i)^m$ as $N\to\infty$ along the chosen sequence. No uniformity in $m$ or entropy convergence is assumed.

## pole

**Spectral determinant** · $\Omega_N$, $D_N(z)$, $\mathcal F_N(z)$, $\omega$

Set $D_N(z)=\det(I+z\Omega_N)$ and $\mathcal F_N=D_N'/D_N$. Use $D$ and $\mathcal F$ for the Fredholm determinant of $I+z\omega$ and its logarithmic derivative.

## charge

**Charged moment** · $Z_n(\zeta)$

For a number-conserving density matrix $\rho_A$ on a right tail with number operator $N_A$, use $Z_n(\zeta)=\operatorname{Tr}(\rho_A^n\zeta^{N_A})$ with no division by the purity. For the XXZ proposal fix $\kappa>0$ and send $t\to\infty$ with anisotropy $\kappa(2t)^{-1/6}$ at cut $\lfloor4t+s(2t)^{1/3}\rfloor$.

## ER

[Eisler and Rácz, propagating quantum front](https://arxiv.org/pdf/1211.2321#page=2) · p. 2, equations (10)–(12)

Airy correlation kernel and counting determinant in the free step-front limit.

## PE

[Peschel, reduced density matrices](https://arxiv.org/pdf/cond-mat/0212631#page=2) · p. 2, equation (12)

Entanglement Hamiltonian for the number-conserving free-fermion correlation matrix.

## TW

[Tracy and Widom, Airy kernel](https://arxiv.org/pdf/hep-th/9211141#page=5) · PDF pp. 5–6, equations (1.11)–(1.15)

Painlevé II boundary data and second log derivative on the half-line. Use the meromorphic identity across zeros.

## BE

[Bertola, poles of Painlevé II](https://arxiv.org/pdf/1203.2988#page=3) · p. 3, Proposition 2.1 and equations (2.4)–(2.6)

The Airy determinant with parameter $\kappa^2$ gives $q^2=-\partial_s^2\log D$ for the branch with leading coefficient $\kappa$.

## JI

[Jia, twist correlators on Hurwitz space](https://arxiv.org/pdf/2307.03729#page=2) · Definition 1.1 and §1, especially pp. 2–3 of the PDF

Prescribed permutation monodromies specify a covering partition function in the induced conformal frame. The microscopic matching is additional.

## GI

[Ginsparg, applied conformal field theory](https://arxiv.org/pdf/hep-th/9108028#page=49) · §7.5

Modular invariant critical Ising partition function. Used only for the continuum comparison.

## HK

[Hashimoto and Kutasov, Hecke operators](https://arxiv.org/pdf/1909.11118#page=7) · equations (21)–(22), zero deformation

Normalization of the weight-zero Hecke average over torus covers.

## SV

[Sijsling and Voight, computing Belyi maps](https://arxiv.org/pdf/1311.2529#page=1) · Introduction, pp. 1–2

Belyi's theorem for compact curves. Transitive permutation triples encode connected three-point covers.

## BR

[Bishop and Rempe, equilateral triangulations](https://arxiv.org/pdf/2103.16702#page=5) · Introduction, PDF p. 5, paragraph on approximating compact surfaces

Density in moduli. This supplies no stability estimate for numerical reconstruction.

## MW

[McNamara and Wang, reconstruction of unitary quantum field theories](https://arxiv.org/pdf/2607.01322#page=7) · Theorem 1.1, Axioms 4.1–4.5 and footnote 5

Preprint. Reconstruction up to unitary isomorphism under the specified functorial assumptions, with finite, factorizing, reflection-positive amplitudes. Gravitational anomalies are outside this statement.

## KR

[Krajnik, fluctuations at a quantum spin front](https://arxiv.org/pdf/2612.05902#page=51) · §5.3, equations (5.38)–(5.42)

Preprint. The counting limit for $|\zeta|\le1$ at filling one gives weight $e^{-4\kappa^2r}$. Higher charged moments are an extra conjecture.

## BC

[Bonsignori and Calabrese, symmetry-resolved entanglement](https://arxiv.org/pdf/2009.08508#page=7) · equation (2.19)

Factorization of charged moments for a Gaussian state. This hypothesis needs a separate test for an interacting chain.
