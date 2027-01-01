# A local inverse of the asymptotic charts

For [PI](pi_waves.md), [PII](waves.md) and [PIV](piv_waves.md)
the powers and the Fourier amplitudes give a second way to read a
distant solution. Take a negative real germ and its state uncertainty.
Convert to $(W,W_t)$ for I and II and set the target equal to
$((W-iW_t)/2,(W+iW_t)/2)$. For IV use the polynomial coordinates
$Z_+,Z_-$ of the chart, inverting h only at an ordinary point.

The two unknowns in the solve are $U=P e^{iφ(T)}$ and
$V=Q e^{-iφ(T)}$. Use them as the first harmonics in the recurrence
and set the evaluation phase to zero. This change is exact:
every nonlinear product adds frequencies, every linear derivative
preserves them, and UV equals PQ. The residual tests are unchanged
with the same phase shift throughout the contour. Thus the leading
map to the target is the identity even when the accumulated phase
varies rapidly with b.

The Newton starts with that identity approximation. Lower orders
save work for early iterates. Only the final order is used in the
[secant and Cauchy inclusion test](bounds.md). Evaluation on a
polydisc includes a uniform contraction test for the Volterra tail
with every choice of amplitudes in the disc. Its integrals are
holomorphic in the amplitudes on the bent contour by uniform
convergence. Hence the inclusion argument applies to the actual
solution map. It proves existence and local uniqueness in the two
centered amplitudes, including the input error. A lower order that
fails its majorant test cannot be used even as an initializer.

Undoing the phase returns the two complex asymptotic parameters
for IV. For I and II evaluate the Weber formulas on the resulting
boxes in the open wave strip. If the measured adjacent shears are
a,c then $d=1+ac=e^{-2π b}$. The five-column identity of PI gives
the complete tuple $(id,(i-c)/d,a,c,(i-a)/d)$. The PII cubic
gives $(a,c,(2i\sin(πα)-a-c)/d)$. This calculation concerns the
actual input germ, provided the inherited error is valid. In
particular, for an atlas germ it inherits the usual estimated
continuation error.

For PIV this gives a numerical connection function even when no
closed gamma formula is available. Given the full spectral datum,
use [the circle solve and local certification](circle.md) at a
regular anchor, then an ordinary Padé atlas from that anchor to
the negative real contact point. The last inclusion test certifies
the two asymptotic parameters conditional on that continuation.
The method is for the oscillatory end around $-2z/3$. For example,
a real pole-bearing solution on that same ray can fail the wave
test even with an accurately known bulk germ.

Only the center evaluation needs the requested absolute accuracy.
For secants and for the Cauchy majorant it suffices to enclose the
same function at a lower order, with the full tail of that order.
The Volterra construction selects the same solution by uniqueness
on the common end. In particular the interval subtraction for each
secant includes the two different truncation errors. The test
requires both the secant step and twice the candidate radius to
be strictly smaller than the Cauchy radius.
