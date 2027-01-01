# The oblique elliptic sectors of PI

Use the conventions and matching results in
[elliptic.md](elliptic.md). This time let λ=exp(iφ), |φ|<π/5,
x=λ(5t/4)^(4/5), u=λt. The scaled variables are
v=y/√(x/λ), w=y′/(x/λ)^(3/4). Use u for differentiation. Then

    v′=w−2v/(5u),   w′=6v²+λ−3w/(5u),
    P(p)=4p³+2λp+A,   Y=u(w²−P(v)),
    Y′=C(v)−Y/(5u),   C(p)=−(8λp+6A)/5.

The elliptic curve p′=r, r²=P(p) must have purely imaginary
actions J_d=∮r dp on a basis of cycles with periods d=∮dp/r.
The homology labels matter for matching. Merely solving two real
equations in the invariants would not keep track of them.

## Two exact primitives

Put s=u−t₀+h, v=p(s), Y=β(s)+D with β′=C(p). The equations
of [elliptic.md](elliptic.md) hold with t replaced by u and
B by Y. In particular f=Y/(2P)−2p/(5r), g=−Y/5−C f. Away
from symmetry rays the horizontal line need not close on the
torus. There is nevertheless no small divisor problem.

Set Δ=8λ³+27A² and put

    V=−15/(8Δ),
    U=V(32λp²/5−24Ap/5+32λ²/15),
    W=64V λ²/25.

At fixed D the following are exact primitives in s:

    Q_f=U Y/r+V Y²+W p,       Q_g=2pY/(5r).

Indeed writing a dot for differentiation in p gives

    P U̇ − Ṗ U/2 + 2V C P = 1/2,
    U C + W P = −2p/5,
    (2P−p Ṗ)/5 = −P/5−C/2.

These polynomial identities prove both claims on differentiating
once. They are also useful for transporting the periods.

## Transport of the marked lattice

Normalize λ to one by p=exp(iφ/2)p₀, B=A exp(−3iφ/2).
This multiplies the periods of the normalized curve by exp(−iφ/4)
and the actions by d=exp(5iφ/4). For its periods P₀ and actions J
at B the Picard–Fuchs equations are

    dJ/dB = P₀/2,       dP₀/dB = −15J/(2(8+27B²)).

For the first identity differentiate under the integral with a
contour missing the roots. For the second, the integral of the
derivative of U/r around the contour is zero. The first algebraic
identity above and ∮ C ds=−2J give ∮ ds/r²=−8VJ, and the period
derivative is −1/2 times this integral. Here U,V,C have λ=1,A=B.

Start with the two marked cycles Ω,c=(Ω+iH)/2 of elliptic.md,
with actions 0,8πi/(5Ω). At a centre B choose R with
D₀=|8+27B²|−54|B|R−27R² positive. On the R-disc both components
have modulus bounded by

    M=(|P₀|+|J|) exp(R(1/2+15/(2D₀))).

This follows by integration along a radius. Equating coefficients
in (8+27B²)J″+15J/4=0 supplies all Taylor coefficients. After
n terms of either series the Cauchy tail is at most M qⁿ/(1−q)
with q=|z|/R at displacement z. Each step transfers the periods
to the *actual* rounded centre used for the next expansion.

To continue from φ₀, let l₁,l₂ be the two complex columns of the
inverse real Jacobian of the map F with entries Re(d Jⱼ).
The rows of the Jacobian are (Re(d Pⱼ),−Im(d Pⱼ))/2.
For an angle change of at most 4ε/5 we have |d−d₀|≤ε.
On the disc of radius r<R the map B↦B−l F(B) has Lipschitz bound

    C₀=Σ |lⱼ|(ε |Pⱼ|/2+15 r Mⱼ/(4D₀)).

Require C₀<1/2 and
Σ |lⱼ|(|Re(d₀ Jⱼ)|+ε|Jⱼ|)<(1−C₀)r, with the old root in
the disc. Thus for every intermediate angle there is a unique
fixed point in this disc and the branch continues. A Newton guess
inside the disc at the new angle has distance at most
Σ |lⱼ| |Fⱼ(guess)|/(1−C₀) from that root. The guesses do not
enter the proof in any other way. This keeps the labels even for
a long chain of steps.

After rescaling, denote the periods by Ω,c, the actions by
J_Ω,J_c and set a=Ω−2c, b=Ω−c. Use t₀ as in elliptic.md.
With ℓ=log(s₄/s₁), the second matching limit, multiplied by λ,
is the function

    β(s)=(8λ/5)(ζ(s)−η_Ω s/Ω)−2J_Ω s/Ω + offset,
    offset=−8λℓ/(5a)−2J_a t₀/a.

To see this use J_d=(3Ad−4λη_d)/5 for any period d. In
particular β′=C(p). The change under d is −2J_d, and
J_c Ω−J_Ω c=8πiλ/5 by Legendre's relation.
