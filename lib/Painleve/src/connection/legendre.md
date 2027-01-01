# One elliptic equation for the complete PIII and PV interiors

There is a common contraction in the two problems. It works
directly with the two asymptotic constants and is independent
of their identification with a particular spectral marking.

## Variables

In PV take X=√(−2δ) z and let γ below be the original γ divided
by √(−2δ). Put p=(y+1)/(y−1), θ=−√(2α)−√(−2β),
d=√(−2β)−√(2α). Use F=4γ p and G=2dθp+d²+θ².

In PIII put P=√γ/2, R=√(−δ)/2, c=√(PR), x=cz, X=8x.
Use q=Py/c and write α,β below for the original α/P,β/R.
Thus q as a function of x has cubic and inverse coefficients
4 and −4. Let h=log q, p=cosh h, χ=sinh h. Now
F=−αq+β/q=(β−α)p−(α+β)χ and G=0.

In either case prime means d/dX, H=(1−p²)(A−p²)/4, and the
equation in the first energy correction D is exactly

    p′² = H + (1−p²)(D+F)/(4X) + G/X²,
    D′ = C − (D+F)/X,     C = 2(p²−A).

Indeed for III, h″=(q²−q⁻²)/16+(αq+β/q)/(8X)−h′/X, so
differentiating D=X(p²−A−4h′²)−F gives the second line.
For V these are (7.6) and (7.7) of
[Shimomura](https://arxiv.org/abs/2012.07321) with D=b−4p.

## The common torus

Write X=λt, λ=exp(iφ). The periods of dz/w for
w²=(1−z²)(A−z²) are a=4K(A), b=2iK(1−A) in the parameter
convention of Arb. The periods of w dz/(1−z²) are

    E_a=4(E(A)−(1−A)K(A)),    E_b=(E_a b−4πi)/a.

The first follows by integrating sn², the second by Legendre.
Their derivatives in A are a/2,b/2 by differentiation on fixed
cycles. Solve Re(λ E_a)=Re(λ E_b)=0 by the frozen Jacobian test
in [pii_elliptic.md](pii_elliptic.md). This is the unique branch
of §2 of the cited paper. The periods of the *square* of the
wave in X are a,2b, since the argument of sn contains 1/2.

Let s=X−shift specify a pole of the limiting p. In V use
p₀=√A sn((s+b)/2). In III put u=s/2 and use

    p₀=−1/sn(u),   χ₀=cn(u)/sn(u),   q₀=p₀+χ₀.

Indeed p₀′²=H(p₀), with q₀=−s/4+O(s³). Under translation
by a the sign of p₀ reverses, under 2b the sign of χ₀ reverses.
The common primitive of C, with offset the regular part at s=0,
is

    B(s) = offset − 8 Z(s) − 2 E_a s/a,

where Z is the logarithmic derivative in s of θ₁(s/a,2b/a).
This follows from the double pole, the integral of C over a,
and the oddness after subtracting the constant. The increments
are −2E_a and −4E_b by Legendre.

## A bounded first primitive and the finite error

Suppose p=p₀(s), D=B(s)+k with s=X−shift+η on an inverse
branch tending to η=k=0 on the punctured horizontal strip.
The first order equations in 1/X have an unusual cancellation.
With r=p₀′, Y=D+F, f=Y/(2(A−p²)) and square root through one,

    η′=sqrt(1+2f/X+G/(H X²))−1=f/X+R,     k′=−C R.

The absence of a first order term in k′ follows from C f=−Y.
Write F=j p+l χ with l=0 for V. Set c=1/(2A(1−A)). A primitive
of f in s at fixed k is

    Q=c(p(1−p²)D/r + D²/4 + 4p²)
      + j(1−p²)/(2(1−A)r) + l pχ/(2A r).

To verify it, multiply by H and use p′=r, r′=Ḣ/2, D′=C with
a dot denoting d/dp. In particular ((1−p²)/r)′=(1−A)p/(A−p²)
and (pχ/r)′=Aχ/(A−p²). The identity is regular at χ=0 after
cancellation where applicable. No lower bound on a frequency
of the ray is needed.

Use the same detours and first exit as in
[boutroux.md](boutroux.md) with radius 0.44 round the pole
and two turning points per cell. The inner distance after a
phase change is d=0.4. Bound |A|<1.2. At a pole take v=±2/p
with v′(0)=1. Then v′²=(1−v²/4)(1−Av²/4). While |v|≤1/2,
|v′−1|<0.1, closing the test on the d-disc. Thus on its boundary
2/(1.1d)≤|p|≤2/(0.9d) and |r|≥0.45 |p|². At a turning point
p²=E with other nonzero branch value F the half-period addition
formula replaces p² and r² by

    E+E(E−F)/(p²−E),    E(E−F)² p²/(4(p²−E)²).

Apply the maximum principle on the doubled torus using these
three circles, treating D as an independent bounded variable.
To bound D first use the harmonic periodic modification of B
as in [piv_elliptic.md](piv_elliptic.md), now with
κ=8π/Im(conj(a) 2b). On the pole circle |p²−4/s²|≤2/d²,
so |B−offset+8/s|≤d(4/d²+2|A|) by integrating the regular part.

Let T=Re t at the read and Z=2 sup|f|+sup|G/H|/(T−1).
Require Z/(T−1)<1/2. Then |R|≤E/|X|² with
E=(Z²+sup|G/H|)/2. Using the detour integral bounds,
H₁=sup|f|+E/(T−1), H₂=sup|C| E/(T−1), obtain

    |k| ≤ 2 sup|C| E/T,
    |η| ≤ (3 sup|Q|+2(sup|f| H₁+sup|∂Q/∂D| H₂+E))/T.

Indeed dQ/dX=f(1+η′)+(∂Q/∂D) k′. Require the displayed bounds
strictly below 1 and 0.04 respectively. This closes the exit
test, and |D−B(X−shift)|≤|k|+sup|C| |η|.

## The spectral phase is still an open step

The two numerical identifications below are **conjectural**.
`legendre_coordinates` inverts exactly these formulas. Their
agreement with continuation is evidence for a choice of marking.
The finite error above applies to a solution specified by the
two limits, independently of this identification. It does not
certify a read from monodromy alone.

### V

In the gauge of irregular.jl take θ₀=2u, θ₁=2v, θ∞=−2m=θ,
where u,v,m are the three returned exponents. The paper's
canonical sector in (2.1) uses the upper pair of columns.
Conjugate both loops by the lower shear with entry infinity[1]
to obtain M,N. Check (NM)₁₁=exp(−πiθ).
Write P=M₂₁ N₁₂ and h=M₁₁ for φ<0 or exp(−πiθ)/N₁₁ for φ>0.
The numerical prescription is

    l=log P+πiθ,    x₀=−(b l+a log h)/(πi)−aθ/2,
    shift=x₀+b,    offset=(−8l−2E_a shift+8πi)/a.

The offset follows by evaluating the primitive at s=−b where
p=0, Z(−b)=πi/a and the logarithmic derivative of the even
theta function in §2.2 vanishes. Compared to literal substitution
in Theorem 2.1 and the definition of β₀ there, these formulas
replace P,h by −P,−h. This shifts x₀ by a+b modulo 2a,2b.
For PV(1/8,−1/8,1/3,−1/2), y(1)=−1, y′(1)=1/8, φ=0.5,
the absolute discrepancy in p at t=200 is about 1.63 with the
literal substitution and 0.00876 with the indicated shift. The
discrepancy is in the leading wave. One must still justify the
two signs, including the path choices in the WKB periods.

### III

Use [Shimomura, §2 and Proposition 7.1](https://arxiv.org/abs/2211.00886)
with dependent variable 1/q, θ₀=−β/4, θ∞=1+α/4. The elliptic
modulus in that paper is 2−4A. Indeed the substitution
z=i(λ−1/λ)/2 maps the spectral quartic to the Legendre curve
and transforms its action differential into 2/i times the
Legendre differential. The marked periods in that coordinate
are a₃=i(σa/2−b), b₃=ia/2, and J₃=2i(σE_a−2E_b) for the
first action, where σ is the sign of φ. One can identify the
cycles near A=0 by the finite period iπ and the logarithmic
period 2 log 4−log A+σiπ, then continue. In terms of the
shift Δ=8x₀ one has q=−(X−Δ)/4 to first order at the limiting
zero. Expansion of (4.2) gives −exp(iφ) Bφ=D+8h′+4q+O(1/X).
The last two terms cancel the pole of D at Δ with zero regular
part, giving the offset formula below from Proposition 7.1.

Use L,U for lower and upper shears, J for column interchange,
T for the inverse of `connection`, s,t for `infinity`, `zero`.
The two frames to test are G=J L(−t₁) T L(s₁),
H=J T L(s₁) U(s₂). The data combinations used numerically are

    P=G₁₂G₂₁/det G,
    g=−exp(−πiθ₀) G₁₁H₂₂/(G₂₁H₁₂)   for φ>0,
    g=−exp(−πiθ₀) G₁₂H₂₁/(G₂₂H₁₁)   for φ<0.

Then

    Δ=−4i((a₃ log P+b₃ log g)/(2πi)−a₃(θ₀−θ∞+2)/4−b₃/2),
    offset=2(4πi−4 log g−i ΔJ₃/4)/(i a₃).

This choice came from inverting the measured phase and energy
along ordinary atlases. It differs from inserting G,H as the
paper's connection matrices. In particular P uses the other
diagonal product after a column interchange. The spectral
identification needs proof before using either of the III and V
maps as an unconditional enclosure from a germ.
