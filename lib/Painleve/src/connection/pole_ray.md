# The pole-bearing real end of PII(0)

Take x=−z positive, p(x)=q(−x), and set

    r=1/p,    H=p′²−p⁴+xp²−p′/p.

The last term removes the simple pole of the Hamiltonian, with either
sign of residue. Substitution gives regular equations

    r″+xr=−2r²r′+2Hr³,      H′=Hr²−rr′.

The constraint D=r′²−1+xr²+r³r′−Hr⁴ satisfies D′=−r²D.
With t=2x^(3/2)/3, W=√x r, U=W_t, h=H/√x the system becomes

    W_t=U,
    U_t+W = [(1−4W²)U+4hW³]/(3t) + [4W³−3W]/(9t²),
    h_t   = [(2W²−1)h−2WU]/(3t) + 2W²/(9t²).

The polynomial equations include the poles W=0, where U=±1 in the
original r′ coordinate. There is no need to change charts at a pole.

## All orders on the same ray

For the singular regime of [Bothner, (1.20)](https://arxiv.org/abs/1502.03402)
put s₁=−i times the second multiplier in our convention,

    b=log(|s₁|²−1)/(2π),    θ=−arg Γ(1/2+ib)−arg s₁,
    φ=t+b log(12t)+θ.

Expand W,U,h in t⁻ⁿ with finite Fourier polynomials in φ, starting with
sin φ, cos φ, −2b. A harmonic k in row n differentiates to ik in that
row and −n+ikb in the next. At n>0 first solve all modes except
k=±1 for W and k=0 for h. The divisors are 1−k² and ik. The two
missing frequencies in U follow from W_t=U. At order n+1 form the
residuals of W_tt+W and h_t with the right sides subtracted, initially
omitting the three undetermined coefficients. Let S,C be the sine and
cosine coefficients of the first residual and M the mean of the second.
Adding a sin φ + d cos φ to Wₙ and f to hₙ changes these by

    ΔS=4ba+2nd−f,     ΔC=−(2n−2/3)a,     ΔM=4ba/3−nf.

Indeed the fundamental of W³ is 3 sin φ/4; the fundamental of
(1−4W²)U/3 for W=A sin φ is A(1−A²)cos φ/3. Differentiating in
amplitude and phase and using mean W²=A²/2 gives the three entries.
Set the corrected residuals to zero in the order C,M,S. In particular
there is no small divisor at any real b.

## A uniform remainder including every pole

Keep rows through N in all three components. For t≥T take absolute
Fourier coefficient sums in each row weighted by T⁻ⁿ. Bound the
residuals above order N by replacing every product by convolution of
these nonnegative sequences and retaining only total orders >N. For
the derivative only the lowering term of the last row remains. Let B
be the sum over all three residuals at T times T/N. Integration to
infinity gives B(T/t)^N since every discarded term has order ≥N+1.
The free propagator is a rotation and a constant; its entries have
modulus at most one. For P,Q,R the three series norms enlarged by
2B, an upper bound on the weighted Lipschitz constant is

    ((8PQ+12RP²+1+4P²+4P³)/3 + (12P²+3)/(9T)
       + (4PR+2Q+2P+2P²+1)/3 + 4P/(9T))/N.

If this is below 1/2, integrating the nonlinear defect from infinity
gives a contraction on the ball of radius 2B in weight (t/T)^N.
It constructs a real solution. It satisfies D=O(1/t) by its leading
terms, while r²≤(1+o(1))/x. A nonzero D solving D′=−r²D could not
decay as x^(−3/2), so D vanishes. Thus this really is a PII chart.
It bounds the reciprocal and its derivative through every real pole;
an affine value requires the reciprocal interval to exclude zero.
