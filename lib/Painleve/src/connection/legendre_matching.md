# Marking the two Legendre waves by monodromy

The phase conventions matter already in the leading term of the
[elliptic chart](legendre.md). We compute the direct monodromy **on
a section** of the nonlinear flow. For V use y = −1 with a specified
sign of the slope. For III use a movable zero with slope −2. The two
variables on each section are the time X of crossing and a free energy
parameter. This eliminates the need to transport logarithms of
eigenvectors with moving zeros around the elliptic cycles.

The input results from the literature are indicated explicitly below.
The argument uses the limiting Stokes graphs and local WKB analysis.
It does not use either published formula for the phase shift.
Only an o(1) calculation is needed here. Finite errors come entirely
from the nonlinear estimates in legendre.md.

## Inverting a section

Keep the direction fixed in either open quadrant next to the positive
real ray. All limits below are uniform for X in a bounded window around
the ray and the section energy in a bounded set. The two monodromy
coordinates, in logarithms on local charts, have the form

    Z = M (X,energy)ᵀ + constant + o(1)   mod 2πi ℤ²

with M constant and invertible. This statement concerns the spectral
problem for arbitrary trial data at X. The spectral map is holomorphic
locally, also on the zero section used for III. This follows for example
by the convergent integral construction of canonical columns on
recessive paths in [bounds.md](bounds.md), locally uniform in the
coefficients. The leading exponentials stay bounded away from zero
and infinity by Boutroux and boundedness of the energy.

For given admissible data, drop o(1) and solve modulo the logarithm
lattice. The projected X values are a full lattice translate, computed
below. In any fixed strip their energies are bounded. Indeed the action
periods multiplied by the ray direction are imaginary, so the two real
parts determine the complex energy using two noncollinear periods.
Around each predicted pair in such a strip there is an exact pair
at distance o(1). Subtract the leading logarithms using the small
branch of log(1+o(1)), then subtract M⁻¹ times the resulting remainder
from the predicted pair. On a fixed small closed ball the resulting
map is a contraction for large X by Cauchy's estimate on the doubled
ball. The fixed point has the required two spectral coordinates.
The reconstruction of the orbit below and uniqueness of the inverse
monodromy problem identify its germ with the prescribed solution on
the indicated lift. In particular there is no assumption that the
prescribed solution crosses the section infinitely often.

This gives both limits on every fixed-width punctured strip. To see it,
use a nearest predicted crossing in a wider strip. Its distance is
bounded by a fundamental cell diameter. On bounded translates the
first-order systems below are regular perturbations of their autonomous
limits. Follow a compact path from the crossing to the desired point
avoiding the finitely many singularities of the limiting coordinates
on these translates. Continuous dependence (or the integral inequality
on a chain of small discs) gives o(1) for the state **including the
energy variable**. Uniformity follows by a finite covering of the
compact part of the cell outside the deleted discs. At regular turning
points use the original second-order equation instead of dividing by
a velocity. Where an inverse phase is needed, delete turning points too
and take the local inverse close to the given translate. Adjacent reads
select the same inverse by local uniqueness. This supplies the
qualitative boundary condition for the first-exit proof.

## V on the section y = −1

Use the notation of [Shimomura, v9](https://arxiv.org/abs/2012.07321v9).
The residues in irregular.jl are (1.1) with the gauge u=1, z there
equal to the first diagonal entry minus θ₀/2, and

    θ₀=2u,   θ₁=2v,   θ∞=θ=−2m

for the three exponents (u,v,m) in the return value. The frame used for
the two loops has recessive columns on the rays −π,0 of Xξ.
The frame (2.1) uses π,0. Hence conjugate both matrices by the first
lower shear as in pv_boutroux and write them as M,N. The loops are
based above 0 and 1 and (NM)₁₁=exp(−πiθ). Put

    P = M₂₁ N₁₂,    h = M₁₁ (φ<0) or exp(−πiθ)/N₁₁ (φ>0).

For finite nonzero P,h these determine both diagonal pairs by the
product relation and the prescribed traces. Fix M₂₁=1 by diagonal
conjugation. Then N₁₂=P and both remaining entries follow from the
determinants. Neither matrix is scalar. Uniqueness here is Proposition
3.2 and the monodromy parametrisation of §3.1.

At the trial point take p=0 and 2p′ tending to **+√A**, hence

    y = −1,    dy/dX = −sqrt(A+D/X+4(d²+θ²)/X²).

The parameter aφ of (3.10) is A+D/X at this point. Use (4.4) and
Proposition 5.2 of the cited paper, *before* converting the diagonal
connection integral to logarithms. We detail this step since a square
root recovered just from its square can lose a sign.

In the notation (5.4) the two leading off-diagonal entries are opposite,
proportional to ζ/(ζ²−1) in the centred spectral coordinate ζ=2ξ−1,
and the leading diagonal is even. At the two simple turning points
ζ=±√A the diagonal is nonzero (A≠0,1). Thus the quotient d₀/c₀ of
the **actual** upper-to-diagonal ratios in (4.4) tends to −1.
The traceless diagonal connection (5.3) tends to zero on the integration
paths. Indeed its numerator is a Wronskian of proportional functions
to leading order. There is no exceptional contribution from ζ=0.
On the sheet between the turning points the leading diagonal b₃(0)
equals μ(0)=√A/4, so use the eigenvectors with denominators μ+b₃,
which are regular there. On this sheet a zero of μ+b₃ away from
the ends would require an off-diagonal zero. At infinity both
diagonal entries of the eigenframe tend to 1 and the connection is
integrable. Near a simple turning point the bound on the connection is
a constant times inverse square-root distance, locally uniformly.
These observations also remove any apparent exclusion of coalescing
off-diagonal zeros from the outer WKB approximation used for (4.4):
the change of basis and its derivatives on a compact neighbourhood of
zero are uniformly regular and the eigenvalue gap is bounded below.
The paths for these combinations avoid the fixed singularities ±1.
One must not indent separately round the two zeros on the other sheet.

Consequently (4.4) gives exp(πiθ)P = **+** exp(2J₁−2J₂)(1+o(1)).
For h the corresponding exponential is exp(J₂−Ĵ₂). By Proposition
5.2 the actions are −X E_a(aφ)/4 and X E_b(aφ)/4−πiθ/2 respectively.
Their derivatives in the modulus are a/2 and b/2 for the periods
E_a,E_b, so

    log P + πiθ   = −X E_a/4 − aD/8 + o(1),
    log h + πiθ/2 =  X E_b/4 + bD/8 + o(1).

The determinant is nonzero since E_a b−E_b a=4πi. With
l=log P+πiθ the predicted crossings and marked pole are

    x₀ = −(b l + a log h)/(πi) − aθ/2     mod 2a,2b,
    shift = x₀+b,    offset = (−8l−2E_a shift+8πi)/a.

Indeed at s=−b the wave has p=0, 2p′=√A and Z(−b)=πi/a.
The energy here is D=(−8l−2E_a x₀)/a, giving the stated offset.
Changing either logarithm by 2πi translates the crossing and changes
D by exactly the increments of B. Bounded translations from the section
use the equations for p,p′,D in legendre.md. On the limiting solution
one can avoid p²=1 by a detour.

In these markings literal use of Theorem 2.1 and β₀ in §2.2 would
insert extra πi in **both** logarithms and move the crossing by a+b.
The direct calculation above instead keeps the sign of d₀/c₀ and
does not use a third-kind integral with a choice of logarithm lift.
For PV(1/8,−1/8,1/3,−1/2), y(1)=−1, y′(1)=1/8 and φ=0.5 the two
predictions differ enough to distinguish them by ordinary continuation.
The discrepancies in p at t=200 are about 1.63 and 0.00876 respectively.
