# A radial connection from zero to infinity

For III and V, `connection_ray(e,data)` takes the marked spectral
datum and computes the power and amplitude at zero, a bridge in log z,
an ordinary atlas in log z out to the contact point, and the two
oscillatory amplitudes at infinity. It requires the two-power regime at
zero and a nonzero oscillatory frequency in the selected regime
at infinity. For III choose a branch of the equilibrium, for V the
end is around −1. A solution with another dominant balance can fail
the local inverse or its residual test.

At unit radius the two log charts use the same local coordinate. The first is for $(q-q_0)/(A z^ρ)$ and the second for q.
Transform the germ by the product rule with interval arithmetic.
At the other end the local inverse uses the full state error with
the derivative converted back from log z. The wave series is an
actual solution in a neighborhood of the contact point by
[the inclusion test](wave_read.md). Uniqueness of the initial value
problem identifies it with the original solution there. Further
outward reads reevaluate the wave tail test at the requested point.
This remains conditional on the usual Padé estimates on the finite
bridge and atlas. The inner powers and the outer oscillator use
independent tail bounds.

The construction uses spectral data only at the input. In particular
the oscillatory amplitudes are obtained by nonlinear continuation,
without an additional hypothesis about a closed formula for the
constant in the phase. The overlap in the example is deliberately
inside the finite atlas, so that comparing the two independent
representations there checks both the amplitude and accumulated phase.

## Lift and rotation

Let $ω$ be the oscillator frequency, with either sign selected by
`orientation`. The real radial argument r of the returned object maps
to $z=r\,|ω|/ω$. Its log coordinate includes $2πi$ times `turns`,
so the inner powers and the finite chart use the same lift. The
logarithmic derivative is $zq'$, including the complex direction
factor at unit radius. The germ returned to the caller always has
the physical derivative. The represented direction can have a tiny
rounding error. The wave calculation uses the translated contour
through the actual complex value $t=ωz$. The Fourier coefficients
are computed once for the whole outer chart. The weights and the
tail bound are evaluated anew at every query.
