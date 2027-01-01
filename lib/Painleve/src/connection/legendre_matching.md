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

For clarity write u=√A temporarily and ζ=2ξ−1. The first diagonal
entry of the residue at 0 divided by X tends to (u−1)/8. Substituting
the two residues, multiplying the spectral coefficient in ζ by
4(1−ζ²)/X and taking the limit gives

    [ u−ζ², (u−1)ζ ; −(u−1)ζ, ζ²−u ].

Its squared eigenvalue is (1−ζ²)(A−ζ²). At the two simple turning
points ζ=−u,+u the diagonal is nonzero (A≠0,1) and the upper-to-diagonal
ratios are +1,−1 respectively. Thus the quotient d₀/c₀ of the
**actual** ratios in (4.4) tends to −1. The algebra is checked in
[fifth_section](../../../../lean/PadeTaylor/Painleve/Boutroux.lean).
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

## III on the section q = 0, dq/dx = −2

Here we give the scalar connection calculation, including the Airy
multiplications. Use [Shimomura, v3](https://arxiv.org/abs/2211.00886)
for the normalized sectors (§2), the limiting graph (§4.1, Figures
4.1 and 5.1–5.3) and the Boutroux branch (§8). The special section
admits a scalar reduction **without a finite apparent singularity**.
This also gives a way to distinguish the two products of entries of a
connection matrix without matching a singular eigenframe at a cut.

### Spectral and nonlinear coordinates

In the variables x=X/8,q of legendre.md use the PIII pair of
[bounds.md](bounds.md) with p=c=1/2 and spectral parameter iλ.
For arbitrary γ,δ this amounts to substituting iλ√(R/P) for the
original spectral parameter with the square root c/P in the notation
of legendre.md. Put θ₀=−β/4, θ∞=1+α/4 for the rescaled parameters,
m=−θ∞/2, n=−θ₀/2. Write

    R₁ = [m,U;V,−m],   T = [a₀,b₀;d₀,−a₀],
    Aλ = ix σ₃/2 + R₁/λ − ix T/λ²,
    q = xb₀/U,   W = UV/x²,    a₀²+b₀d₀=1/4,   tr(R₁T)=n.

This is (1.2) of the cited paper with y=1/q, z=x(a₀+1/2),
−zv=qU. The λ⁻² coefficient of −det Aλ is x² C/4 with
C=4(a₀+W+m²/x²). Define K by C=2−4A−4K/X. For differentiation
in x the deformation equations give

    q_x = (1+4m)q/x − 2q² − 4a₀,
    (a₀)_x = 2(n−2ma₀)/x − 4qW,     (a₀+W)_x = −2W/x.

Thus K_X=K/X+2W+2m²/x². This is a regular system for q,a₀,K
on bounded translates of a large X. In particular at the section
a₀=1/2, b₀=0 we may prescribe K freely, set U=x, d₀=(n−m)/x
and V=xW, as in `_third_zero`. This is an ordinary point of the
matrix deformation. Off the zero set, eliminating a₀,W gives exactly

    K = D + 8h′ + 4q − 4/X,     h′ = q_X/q.

In the limit the normalized solution out of the section satisfies
q₀′²=((q₀²+1)²−4A q₀²)/16 and q₀′(0)=−1/4. It is the wave in
legendre.md. Its energy K has derivative 1−2A+q₀²+4q₀′, which is
also the derivative of B+8q₀′/q₀+4q₀. The singular terms at zero
cancel and the regular part is exactly the offset of B. Thus at a
predicted crossing X=Δ use **K=offset**.

### Frames and uniqueness

On the positive normalized lift let s,t be the two pairs of shears
at infinity and zero and F the inverse of `connection`. Use L and U
for lower and upper shears and J for interchange of columns. Up to
common left and right diagonal factors the two matrices of §2.1 are

    G = J L(−t₁) F L(s₁),    H = J F L(s₁) U(s₂).

Indeed at infinity the rays of the ordered pair in the original
spectral variable go from (−π,0) to (π,0) and then (π,2π).
At zero the reciprocal construction starts at (2π,π) in the original
variable. Replacing the first ray by 0 multiplies on the right by
L(t₁). The positive eigenvalue of T has exponential +ix/(2λ)
at zero, so interchange the columns to put −ix/(2λ) first.
For a complex scaling centre these rays by subtracting arg(Pz)
at infinity and adding arg(Rz) at zero. The rotations used here
continue the frames from positive X without an extra turn.

The invariants we require, writing σ=sign φ, are

    P = G₁₂G₂₁/det G,
    R₊ = G₁₁H₂₂/(G₂₁H₁₂),     R₋ = G₁₂H₂₁/(G₂₂H₁₁),
    g = −exp(−πiθ₀) Rσ.

For clarity fix determinant one at each end. Then H₂₁=G₂₁,
H₁₂=exp(πi(θ∞−θ₀))G₁₂. These follow from
H=U(−u) G U(v) and

    L(t) exp(−πiθ₀σ₃) G = H L(s) exp(πiθ∞σ₃)

for the four Stokes entries of §2.1. With P and R₊ finite and
nonzero, fix G₁₁,G₁₂ by the two diagonal freedoms. Recover G₂₁
and G₂₂ from P and the determinant, then H₂₂ from R₊ and H₁₁
from the determinant. With R₋ fix G₂₂,G₁₂ and instead recover H₁₁
first. The two displayed triangular relations now determine all
four shears, since G₂₁ and G₁₂ are nonzero. This argument also
works at P=−1 when the required ratios are defined. Equal full
monodromy data give the same germ: the quotient of corresponding
fundamental matrices is single valued, bounded at both irregular
ends by the common formal factors and sectorial expansions, and
constant by Liouville. The residual diagonal gauge leaves q invariant.

### Scalar equation and WKB error

At the trial point the upper off-diagonal entry is x/λ. Eliminate
the second component and set f=√λ times the first. With
a=ix(1−λ⁻²)/2+m/λ the scalar potential is

    f″ = (−det Aλ + a′ + a/λ − 1/(4λ²)) f,

where differentiation is now in λ. Put C₀=2−4A,
w²=1−C₀λ²+λ⁴, w(0)=1, and ν=θ₀+1, μ=θ∞−1.
To the first two orders the square root differential is

    dS = (iX/16) w dλ/λ² + (iK/8) dλ/w
          + (ν/λ − μλ) dλ/(2w).

In particular the shifts by one arise from a′+a/λ. Squaring the
coefficient gives exactly the potential through degree one in X.
Take the determination w∼+λ² along the outgoing positive infinity
edge, and w∼1 at zero. These lie on opposite sheets with the cuts
in Figure 4.1. The positive exponent at the two ends of the path
has phases iXλ/16−(μ/2)log λ and −iX/(16λ)+(ν/2)log λ.
Multiplying by the common amplitude (w/λ²)⁻¹ᐟ² gives exactly the
scalar formal powers in the chosen column order. In particular the
first component of the positive-exponent column at zero starts one
power of λ later than its second component. The constants relating
these scalar formal normalizations to the vector columns are nonzero
and the same on the two paths with logs continued through the upper
half-plane. Common signs of the amplitude do not affect the ratios.

Here are details justifying the leading transfer rule along the
graph. Write X=e^{iφ}T+O(1) with T real positive and large, and
dS=(T p+r)dλ, so p includes only the leading ray. Use the basis
p⁻¹ᐟ² exp(±∫dS) and its derivatives, along each zero-real-action edge.
Ends at turning points are cut off at distance ρ=T⁻¹ᐟ².
The exponential ratios measured from the adjacent vertex are bounded
on compact edges since r has only integrable square-root singularities.
At distance d from a simple turn, p has size comparable to √d and
r=O(d⁻¹ᐟ²). The scalar residual divided by the trial function is
O(d⁻²), by differentiating twice (the T terms cancel). The Wronskian
has size comparable to T. Variation of constants therefore costs
O(∫ρ d⁻⁵ᐟ² dd/T)=O(T⁻¹ᐟ⁴) in coefficient norm. On the infinite
tails use the same estimate with the **full** phase kept at constant
real part from a fixed large circle to the end. Such a curve exists
by the inverse function theorem in the phase coordinate, since in
λ or 1/λ the phase is linear plus a logarithm and a convergent
inverse-power series. It is asymptotic to the required direction,
inside the canonical sector. In 1/λ use the scalar change of dependent
variable f(λ)/λ to remove the first derivative. At either end p tends
to a nonzero constant and the residual is O(distance⁻²), giving a
convergent O(1/T) integral. The canonical normalizations on these
curves follow from the formal expansions to arbitrary order for fixed
T. This treatment avoids any restriction on the real parts of θ₀,θ∞.

In a turning disc use the analytic coordinate ζ with
(2/3)ζ³ᐟ²=∫p and the Liouville factor. The transformed scalar equation
has potential T²ζ+O(T), uniformly on the disc. Use the exact Airy pair
on the two radial edges where Re ζ³ᐟ²=0. In the coordinate T²ᐟ³ζ
the perturbation is O(T⁻¹ᐟ³), the Wronskian constant and each solution
O((1+|T²ᐟ³ζ|)⁻¹ᐟ⁴) on these rays. The integral of the coefficient
perturbation is O(T⁻¹ᐟ³(1+T²ᐟ³ρ)¹ᐟ²)=O(T⁻¹ᐟ⁴).
The ordinary Airy expansions at the matching radii have relative
basis error O(1/(Tρ³ᐟ²)) and the omitted integral of r there is
O(√ρ). Thus all the matrices below have o(1) errors after stripping
the outer diagonal normalizations, uniformly on bounded windows.
In particular one need not assume any WKB result uniform in a
nonlinear variable approaching a movable zero.

### Which product of entries?

Use the two graph paths from infinity to zero through λ₂,λ₁ and
−λ₂,−λ₁. Near φ=0 the inner root is
λ₁=√(1−A)+σi√A and λ₂=1/λ₁. For φ>0 the outer turn is
counterclockwise and the inner clockwise, taking the short rotation
of the outgoing rays. For φ<0 the rotations reverse. These choices
follow also by resolving the double turn near +1, where w² starts
as 4((λ−1)²+A). They persist on the open quadrants: the real
primitive of the leading differential on the double cover is single
valued by Boutroux, its critical values all agree by the branch
involution and the only critical points are distinct simple turns.
Away from small discs about the vertices and the two ends its zero
level varies by regular isotopy. The incident arcs inside each disc
are fixed by the local normal form. The other path is the half-turn
image, with leading phase reversed.

Normalize the two scalar WKB columns by the same prefactor and order
them +,−. If the outgoing phase is positive imaginary, the old basis
equals the new basis times L(−i) on a clockwise short turn and U(i)
on a counterclockwise short turn. For negative imaginary interchange
L and U. For example on the rays arg ζ=±π/3 the minus solution is
proportional to Ai(ζ), the two plus solutions to
exp(∓πi/6) Ai(exp(∓2πi/3)ζ). Their difference is −i Ai(ζ)
by the Airy identity. This proves the clockwise rule, and exchange
of columns and inversion give the others.

Write E(j)=diag(exp j,exp(−j)), j the integral of dS from λ₁ to λ₂
on the intermediate edge. Let j₀ be the regularized integral from
λ₁ to zero with the zero phase above subtracted. Use hats for the
negative path. Up to scalar factors and diagonal factors on the
right, multiplication **in the order acting on columns** gives

    σ=+1:  G ∼ E(j₀) L(−i) E(−j) U( i),   H ∼ E(ĵ₀) U(−i) E(−ĵ) L( i),
    σ=−1:  G ∼ E(j₀) U( i) E(−j) L(−i),   H ∼ E(ĵ₀) L( i) E(−ĵ) U(−i).

The omitted common left diagonal cancels from the cross ratios.
These are determinant-one inner products. In particular for σ=+1
the two off-diagonals of the inner product in G are i exp(−j)
and −i exp(−j). For both signs one obtains

    P = exp(−2σj)(1+o(1)),   Rσ = −exp(2j₀−2ĵ₀)(1+o(1)).

Using the diagonal product instead would add one to P. This is the
point of departure from Proposition 5.1 of the cited paper. Keeping
the scalar prefactor common on both columns avoids a permutation of
eigenvectors in the middle of the Airy transfer.

### Periods and the half-turn at zero

For dλ/w and w dλ/λ² denote the two period pairs by (a₃,b₃)
and (Jₐ,Jᵦ). The b cycle integrates −2σ times the intermediate
edge from λ₁ to λ₂. The a cycle integrates twice the inner path
from −λ₁ to λ₁ through zero, with the pole of the second kind
understood by continuation. In the Legendre notation,

    a₃=i(σa/2−b),   b₃=ia/2,
    Jₐ=2i(σE_a−2E_b),    Jᵦ=2iE_a.

For example ζ=i(λ−1/λ)/2 pulls the Legendre holomorphic and
action differentials back to 2i dλ/w and (i/2)w dλ/λ².
To fix the integer cycles, near A=0 the short period is iπ+o(1)
by w²∼4((λ−1)²+A) with the edge oriented as above. The long
period is 4λ₁ K(λ₁⁴)=log(16/A)+σiπ+o(1) by λ=λ₁ sin u.
These fix both integer coefficients of each pullforward in the
Legendre basis, one period finite and the other logarithmic.
Continue with the marked edges to the entire open quadrant.

On the b cycle both dλ/(λw) and λ dλ/w integrate to πi.
Indeed primitives are −½ log(λ⁻²−C₀/2+w/λ²) and
½ log(λ²−C₀/2+w). The half-path endpoint arguments differ
by an odd multiple of π, fixed by the same short-period limit.
For j₀−ĵ₀ continue from λ₁ to −λ₁ via the upper half-turn at
zero. The terms in dS with even coefficients give minus half
the a period. The odd coefficients cancel on the radial parts
and give **+πiν/2** on the small half-circle. Equivalently this
is the difference of the subtracted logarithms at the two ends.
Omitting it would change a continuous parameter as well as a sign.
Thus

    log P = iX Jᵦ/16 + iK b₃/8 + πi(θ₀−θ∞+2)/2 + o(1),
    log g = πi − iX Jₐ/16 − iK a₃/8 + o(1).

Since Jₐ b₃−Jᵦ a₃=−8πi these are independent. Inverting gives

    Δ = −4i((a₃ log P + b₃ log g)/(2πi) − a₃(θ₀−θ∞+2)/4 − b₃/2),
    offset = 2(4πi−4 log g−i ΔJₐ/4)/(i a₃).

The logarithm choices translate Δ by −4ia₃ and −4ib₃, generating
exactly 2a,4b. These preserve both p₀ and χ₀. The offset increments
under 2a,4b are −4E_a,−8E_b respectively, as required for B.

## Numerical checks

The section test in `examples/connection_sections.jl` solves the
**direct linear** problems anew at the trial states, with no nonlinear
continuation. It compares each pair of monodromy invariants with the
exponentials of the two predicted periods. The discrepancy at finite
time includes the omitted WKB terms. The separate ordinary-atlas tests
in `examples/connection_piii_elliptic.jl` and
`examples/connection_pv_elliptic.jl` start from a fixed germ and
compare the oscillating values and first energies in both quadrants.
Neither comparison is used to set a sign or a numerical error radius
in the chart.

## All lifts of the four open quadrants

The keyword `ray=j` adds jπ to the angle **without** reducing j modulo
two. Incoming monodromy is always on the original positive normalized
lift. The elliptic variable in the chart is rotated back by −jπ.
The fields `z,value,derivative` refer to the original physical variable
and solution. The interior elliptic coordinates refer to the rotated one.

For V a positive half-turn changes ξ into 1−ξ and X into −X, so the
regular residues exchange. The new dependent variable is 1/y, with
α,β replaced by −β,−α and γ,δ fixed. Thus d changes sign, while θ
does not. Continue the base point of the two loops clockwise from
above to below through the right of 1, keeping X(ξ−1/2) fixed on
the positive imaginary ray. The new left meridian is the old right
one. The outer product is unchanged, so

    (M,N) ↦ (N, N M N⁻¹).

Formal phase constants change by a common diagonal conjugation which
drops out. Two such moves conjugate by NM. Take the signed power
floor(j/2) of this last action and perform one extra move for odd j.
For the computation, let l,u denote the two shears at infinity and
w=exp(−πiθ). The total positive monodromy in the upper frame is

    NM = L(−l) diag(w,1/w) U(−u).

Indeed one full positive turn on the ordered recessive rays amounts
to the formal multiplier times the inverse product of the two changes
of basis. Conjugation by L(l) cancels the last lower factor. Use
this expression for the generator, and the adjugate for every inverse.
Recomputing det from continued meridians can lose all the digits
by the third half-turn.

For III, change (x,q) into (−x,−q), with both normalized parameters
fixed. Rotation of the spectral variable by −jπ keeps the irregular
phase at infinity fixed. In the reciprocal variable at zero the path
has instead advanced by jπ when the canonical frame has moved by
−jπ. Thus the comparison of the infinity frame with the zero frame
acquires j positive monodromies in the reciprocal variable. Explicitly
the canonical frame continued around this difference of paths is the
new canonical frame times its monodromy (up to the formal diagonal
change of log). Hence replace F by

    [ exp(πiθ₀ σ₃) U(−t₂) L(−t₁) ]ʲ F

before the frame changes in §Frames above. This is precisely
`_turn_from_shears(θ₀/2,t)` to the j-th power. The omitted formal
diagonals at the two ends rescale the corresponding shears covariantly
and cancel from the invariants. Powers in either problem use only
multiplication and determinant one, so repeated eigenvalues do not
require a choice of logarithm.
