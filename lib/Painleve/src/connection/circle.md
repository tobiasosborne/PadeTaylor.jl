# A finite circle initialization of the PIV inverse

This construction supplies a starting value to the [certified
local inverse](bounds.md). It needs no initial nonlinear solution.
The discarded exterior jumps and the finite Fourier solve are
approximations. Neither is used in the certificate.

In the spectral gauge of bounds.md let a frame in each sector
have its first column from an odd recessive ray and its second
from an even one. As the angle increases past ray j the new
frame is the old frame times $J_j$, lower unitriangular for j
even and upper for j odd, with off-diagonal entry the shear $s_j$.
This follows directly by subtracting the two recessive columns
with the same leading exponent. Thus a single continued frame
on a circle of radius R has the form $H_j D B_j$ with

* $D=\exp((λ^2/2+zλ+m\log λ)σ_3)$,
* $B_j=J_j^{-1}\cdots J_0^{-1}$ in the sector just past ray j,
* $H_j$ asymptotic to $I+H_1/λ+H_2/λ^2+\cdots$ in its sector.

The continued frame has right monodromy
$M=\exp(2πimσ_3)B_3$. Choose its logarithm $M=\exp(2πi L)$
with exponents $±θ$, $θ^2=-β/8$. The Frobenius expansion implies
that multiplying by $\exp(-iϕL)$ at angle ϕ leaves exactly
nonnegative Fourier modes. This remains true for θ=0 with the
nilpotent logarithm. Other resonances require more local data.
Cayley–Hamilton gives the right factor as

$$\cos(ϕθ) I-\frac{\sin(ϕθ)}{\sin(2πθ)}(M-\cos(2πθ)I).$$

Discard exterior jumps beyond the circle. Their triangular entries
contain the recessive-to-dominant ratio $O(e^{-R^2+O(R+\log R)})$
on the rays. Approximate H on the circle by a negative-mode polynomial
$I+\sum_{j=1}^N h_j e^{-ijϕ}$. For $Z=D B_j\exp(-iϕL)$ cancel
the first N negative modes of HZ:

$$\sum_{j=1}^N h_j Z_{j-k}=-Z_{-k},\qquad k=1,\ldots,N.$$

Solve this block Toeplitz system for both rows. Use midpoints of
the angular cells to avoid the jumps. Increasing R alone can make
the solve ill-conditioned. The default R=3.5 and N=36 target
a rough seed near the origin in machine arithmetic.

Take $H_j≈R^j h_j$ for j=1,2. Equating the constant and inverse
linear powers in $H'=AH-HD'D^{-1}$ gives
$U=-2(H_1)_{12}$, $V=2(H_1)_{21}$ and

$$q=4(H_2)_{12}/U-2z+2(H_1)_{22},\qquad
q'=q^2+2zq+4m-2UV.$$

The ratios and diagonal entries remove constant diagonal conjugacy.
Use these two values only as the initial guess. Return a germ
only after the two direct monodromy coordinates pass the Arb
contraction test, including their input error boxes.
