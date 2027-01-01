# The marked elliptic lattice of PIV

Use the quartic convention of
[Shimomura, §2](https://arxiv.org/abs/2410.20347), λ=exp(iφ),
0<|φ|<π/4. The integral curves have

    r² = p⁴+4λp³+4λ²p²+4λ³A p,

and periods Ω=∮dp/r, actions J=∮(r/p) dp. Scaling out λ
multiplies the normalized periods by 1/λ, actions by λ². We
compute the two marked cycles from convergent hypergeometric
series instead of contour quadrature.

## Picard–Fuchs equation and initial data

In normalized variables write P=p(p(p+2)²+4A), r²=P. Then
J′(A)=2Ω, J″(A)=−4∮p dp/r³, by differentiating off the cuts.
The differential with numerator

    −4A(8−27A)p−6P²/p = R′P−RP′/2,
    R=−3p⁴−18p³−32p²+(6A−16)p

and denominator r³ is exact, namely d(R/r). Here primes on
polynomials denote p derivatives. Thus A(8−27A)J″=6J.
Put z=27A/8, F(z)=₂F₁(1/3,2/3;1;z). Differentiating gives
the Gauss equation for Ω. The normalized a-period is finite
at A=0 and the b-period is finite at A=8/27. The limiting
double roots at 0 and −2/3 give respectively −πi and π√3
by integrating dp/r about the short cuts, with the orientations
of Fig. 2.1. The signs also follow from J_b(0)=−4, Im(b/a)>0
and their Corollary 8.10. Since the regular Gauss solution at
each endpoint is unique up to scale,

    a=−iπ F(z)/λ,          b=π√3 F(1−z)/λ.

Integrating from the endpoint where each action vanishes gives

    J_a=−9πi λ² A(1−z) F′(z),
    J_b=9π√3 λ² (A−8/27) z F′(1−z).

Both satisfy dJ/dA=2λ³ Ω. Their Legendre relation is
a J_b−b J_a=4πiλ.

## Enclosures

Use the smaller of z and 1−z by modulus, denoted x. The power
series at zero and the zero-balanced Gauss continuation at one are

    F(x)=Σ cₙ xⁿ,
    F(1−x)=(√3/(2π)) Σ cₙ (dₙ−log x) xⁿ,
    c₀=1, cₙ₊₁/cₙ=(3n+1)(3n+2)/(9(n+1)²),
    d₀=3 log 3, dₙ₊₁−dₙ=2/(n+1)−3/(3n+1)−3/(3n+2).

The constants follow from the triplication and reflection formulas
for Γ in the continuation formula. In particular 0<cₙ≤1 and
dₙ=2ψ(n+1)−ψ(n+1/3)−ψ(n+2/3) is positive by monotonicity of
the digamma and decreasing by the recurrence. For both power
series with coefficients cₙ and cₙ dₙ use the common tail bound
4ρ^(N−1)(N+1)/(1−ρ)² at ρ=|x|<4/5, also covering their first
derivatives after retaining indices below N. Only then multiply
by the logarithm and differentiate the product.

Use the frozen inverse Jacobian contraction of
[pii_elliptic.md](pii_elliptic.md), now with the two complex
derivatives 2λ³a and 2λ³b. The real parts of both actions vanish
at the resulting point. The uniqueness in §8 of the cited paper
identifies A. A separate numerical check of the marking evaluates
℘(b/3)=λ²/3 and ℘′(b/3)=−λ³A, so this is a pole of residue −1
of p(s)=λ³ A/(℘(s)−λ²/3).

## The linear spectral frame

Use the package equation with parameters α,β. In this section scale
the independent variable by T=x²/2=λ²t, and put Q=q/x, W=q′/x².
The periods a,b and actions J in the formulas below are normalized
(multiply the original periods by λ and divide the actions by λ²).
Write d=b/3, p(s)=A/(℘(s)−1/3), r=p′, P(p)=r² as above at λ=1.
Use Z(s)=ζ(s)−η_a s/a, where η_a is the full increment of ζ.
Then

    p(s)=Z(s+d)−Z(s−d)+c,   c=−2Z(d)=4πi/(3a)−2/3,
    r/p=2Z(s)−Z(s+d)−Z(s−d).

These follow by poles and parity. For c use the duplication formula
at d with ℘(d)=1/3, ℘′(d)=−A, ℘″(d)=2A. For an independent check
of the marking, as A increases from zero to 8/27 the period a is
negative imaginary and b positive real. The integral of p along
a about the outer cut tends to −2a as A tends to zero and the
integral along b tends to −2b/3 as A tends to 8/27. The two
integrals are ac and −2b/3 respectively, by the theta quotients
and continuity. Use this marking throughout. In translating the
signed shift of the paper use the negative of its additive shift
for this marking. Equivalently, the signs can be fixed directly
by the two logarithmic monodromy equations below.

Put m=−(1+α)/2, choose θ²=−β/8 and write a₀=(q′−q²−2xq)/4
for the diagonal residue in bounds.md. In the notation of (1.1)
of the paper the parameters and solution are

    α*=1/2+2θ,   β*=2(θ−m),   M=α*−β*=−α−1/2,
    y=2(a₀−θ)/q,   y′=−2qy−2xy−y²−β*.

Indeed substitute the old spectral variable ξ²/2 and left multiply
the old frame by diag(k√ξ,1/(k√ξ)) times the lower unit shear
with entry −y/U, where the old upper constant is U and k²U=i u
in the notation y=uv of (1.1). The residue is triangularized
because a₀²−θ² is the negative product of its off-diagonals.
The new diagonal is ξ³/2+(x+y)ξ+α*/ξ. The upper entry becomes
i u(ξ²−q) and the lower i v(ξ²+q+y+2x+β*/y).
Here u′/u=−2x−q. The normalization at infinity differs only by
a constant diagonal. Thus s₁s₂,s₂s₃ of (1.1) are Julia products
2,3. Identities obtained off the divisors extend by continuity.
For V=y/x the leading solution is p(S), with

    F=1+s₁s₂,   G=1+s₂s₃,   H=FG−1,
    l=log F for φ<0,   l=−log G for φ>0,
    χ=(a log H−b l)/(2πi)+M b/3,   S=T−χ.

The leading Q is −(p′+2p+p²)/(2p)=p(S+d) by addition.
In particular the direct shift used in the code is χ−d.
Neither sign choice for θ enters that shift.

## The second limit, including the derivative term

Define the scaled energy of the *direct* dependent variable by

    D=T(W²/Q−Q(Q+2)²−4A)+2αQ+β/(2TQ).

Use the same expression for y with parameters 2α*−β*/2, −β*²/2,
and add 2(2α*−β*) to call the result B. In the notation of (4.2)
it is 4λ² Bφ(t). Substitution of y′ above gives the exact identity

    D=B−2(Q+V)−2.

For clarity we derive the constant from the period integrals
(6.1)–(6.6) of the paper. A formula containing just one theta
derivative at S would miss a term −2r/p. The discrepancy can
also be detected by differentiating the energy identity.

In the normalized variables z₊=p(S+d), z₋=p(S−d) to leading
order, at Abel coordinates v₊=S+d and v₋=−S+d respectively,
with sheets specified by (6.2)–(6.3). The differential W(z) dz
of (6.5) becomes the difference of the following two functions
times du on z=p(u):

    f_v(u)=p(v)+r(v)/(p(u)−p(v))
          =Z(u−v)−Z(u+v)+2Z(v+d)−2Z(d).

Compare residues, then evaluate at u=0. For the a and b integrals
of the difference, the terms Z(u−v)−Z(u+v) contribute respectively
zero and 8πi S/a modulo imaginary logarithmic periods. The constant
terms give 2a R and 2b R where R=Z(S+d)+Z(S−d). These statements
follow by taking log derivatives of theta one. In particular
R=2Z(S)−r/p, which retains the derivative term. In using the
asymptotic monodromy equations only their **real parts** are needed,
so all logarithmic periods drop out.

Specifically, in our oriented basis the real parts of l and log H
equal those of the following expressions up to o(1):

    T J_a/2 + a B/4 − a R/2 + M ac/2,
    T J_b/2 + b B/4 − b R/2 − 2πi S/a − M b/3.

Here the action term uses dJ/dA=2Ω. The boundedness of B and
replacement of the curve by its limit in the remaining integrals
are the estimates of §6. The leading matching is used only away
from fixed small discs about poles, zeros and turning points. In
particular the substitutions above apply on narrower such strips.
The real system for B is invertible since Im(b/a)>0. Inserting
a J_b−b J_a=4πi gives

    B=2R−2T J_a/a+4l/a−2M c+o(1).

Using the exact change to D, let s=S+d=T−shift. Then

    D=β₀(s)+o(1),
    β₀(s)=2(Z(s−d)+Z(s+d))−2J_a s/a+offset,
    offset=4l/a+(2−2M)c+2−2J_a shift/a.

This has derivative C(p)=−6A−2p(p+2). In fact
J_a=−2η_a+(3A−2/3)a by integrating P(p)/p and reducing exact
derivatives. Under an increment by a period j, β₀ changes by
−2J_j. The log lifts in shift and offset cancel exactly.

## Finite distance

With the independent variable T above, Q′=W−Q/(2T) and exactly

    D′=C(Q)−D/(2T),
    W²=P(Q)+Q(D−2αQ)/T−β/(2T²).

Write Q=p(s), s=T−shift+h, D=β₀(s)+k and Y=D−2αp. Then
h′=f/T+R, k′=g/T−C R with f=pY/(2P)−p/(2r), g=−D/2−C f.
At fixed k put

    V=3/(16A(8−27A)),
    U=V(4p³+40p²/3+(32/3−12A)p),
    U₁=4U/3−(p²+2p)/(6A).

The exact primitives in s are

    Q_f=(UD+αU₁)/r + V(D²+4p²+32p/3+8αD/3),
    Q_g=pY/(2r).

Differentiate using p′=r, r′=P′/2, D′=C at fixed k. The five
polynomial identities for the coefficients are checked in Lean
by `PadeTaylor.Painleve.Boutroux.fourth`.

Use [the PI detours](boutroux.md) with outer radius 7/25 around
each of 0,a/2,b/2,(a+b)/2 and ±b/3 modulo the lattice. Require
the discs disjoint. Since |a| and the perpendicular height exceed
2 and |Re(b/a)|<2, after reduction the translations tested in
the code exhaust all possible collisions. Bound h by 1/25 and
k by one, so the inner radius is 6/25. The inverse of p is
uniformly regular on this punctured torus. The matching limits
give h,k→0 along the path. On a circle of radius d=6/25 use
n equally spaced centres and subarc radius δ=πd/n. At a centre
with values p,r take

    D₀=|2p³+6p²+4p+2A|,  u=2δ(|r|+δD₀),  p₀=|p|+u,
    M=D₀+u(6p₀²+12p₀+4).

The strict test δ(|r|+δM)<u confines the solution to this tube
by integrating p″=2p³+6p²+4p+2A. Thus |p|≤p₀, |r|≥|r_centre|−δM
and the change in C is at most 4u(p₀+1). For each fixed D the
rational functions in the primitives admit the maximum principle
on the remaining torus. For |D| use instead the harmonic function

    β₀(s)+2iκ conj(e) Im(conj(e)s),   e=λ², κ=4π/Im(conj(a)b).

It is periodic by the Legendre relation and pure imaginary values
of e J_j. It has singularities only at the two pole centres.
Bound its modulus on their circles using the values at the mesh
centres and δ(sup|C|+2κ) for the variation. Restore the linear
part using the initial perpendicular displacement, the detours
and the phase tube. This yields B bounding |D|.

If Z bounds (|p|(B+2|αp|)+|β|/(2T₀))/|r|² for T₀=Re t−1
and Z/T₀<1/2, the square root through one gives
|R|≤(Z²/2+|β| sup|1/r²|/4)/|T|². The same two integrations
by parts and strict first-exit tests as for PI now apply to
Q_f,Q_g. This gives the two finite bounds and the local Cauchy
data returned by `piv_boutroux_state`.

To invert, solve the offset equation for l and the shift equation
for log H. Exponentiation gives one of F,G and the product FG.
Recovering the other by division reconstructs both adjacent
products, with the same nonvanishing hypotheses as the forward map.

## All eight open sectors

For ω=i^j apply the calculation to Y(z)=q(ωz)/ω with parameters
((−1)^j α,β). Here is the spectral identification for one step.
Let A be the spectral matrix in stokes.jl, and A₁ that for Y.
For q(iz)=iY, q′(iz)=Y′, put

    G = [1               0]
        [−2ξ−2z−Y        i].

Then G′=A₁(ξ)G−G iA(iξ), differentiating in ξ. Indeed
a=(Y′+Y²+2zY)/4 becomes a₁=a−Y(Y+2z)/2 and m₁=−m−1.
The difference of the two lower left residue terms is
2(a₁²−a²)/Y, cancelling (2z+Y)(a+a₁). The constant term
remaining in that entry is −2. The other entries vanish
by the same substitutions. Thus the normalized columns
interchange up to fixed scalar factors. The reciprocal
factors in adjacent Stokes multipliers cancel in the products.

Each step shifts the spectral directions up by one quarter
turn. When passing index 4 the actual product there is s₄s₅
with s₅=exp(4πi m)s₁, since ray 1 at argument zero compares
two first columns against a recessive second column. A pair
entirely in the next turn has cancelling powers. This gives
the factors in `twist` and also their inverse. The physical
Q is unchanged, W and D acquire (−1)^j, and the pole residue
is unchanged.

## Isolating a pole of either sign

Use the canonical frame and σ=±1. The limiting pole at
T*=shift+n a+m b−σ b/3 has residue σ. Put q=1/Q,
S=−q²W, g=D−2σ/q. Then

    q′=S+q/(2T),    g′=2(σS−1−2q)/q²−6A−g/(2T),
    S²=(1+2q)²+4A q³+[(2σ−2α)q²+g q³]/T−β q⁴/(2T²).

Take the root through σ. Rationalization gives a regular system
in q,g. Read at T=T*+0.29σ and compare to q₀=1/p. Write
M=Re(conj(λ²)T*)−1, G=|g_entrance|+4 and
ε=(2+2|α|+|β|+G)/M. Require M>100, |A|<0.35 and
E=4(|q−q₀|_entrance+ε)<0.01.

On T=T*+σh, 0≤h≤0.29, use the tube
|q−y|≤0.1, y=(exp(2h)−1)/2<0.4. There |1+2q|≥0.8+2y
and |q|≤y+0.1. Thus |4A q³/(1+2q)²|<0.07, and the extra
terms in the square are at most ε|q|² while |g|≤G.
The root has positive real part after multiplication by σ
and |σS−1−2q|<0.12. These follow from the square root
through one by division by the sum of roots. In particular
|g′|<4. With the terms containing 1/T dropped the solution
q₀ starting at zero stays within 0.29 exp(0.58)·0.12<0.063
of y. On the tube the autonomous square root has derivative
of modulus below 4 by direct differentiation. The remaining
perturbation of q′ has modulus below ε. Check the entrance
sign, then integrate back from the entrance. Gronwall gives
|q−q₀|≤E since exp(4·0.29)<4, closing both tubes.

At T* we now have |q|≤E. On the disc of radius 1/20 use
|q|≤0.08 and |g|≤G. The same root estimates give |q′−σ|<1/5,
|g′|<4, closing these bounds over the total path of length
less than 0.35. Contraction of T↦T−σ q(T) gives one zero
within 5E/4, unique on the whole disc by the derivative bound.
At it q′=σ, hence Q, and also the physical solution, have
a simple pole of residue σ.
