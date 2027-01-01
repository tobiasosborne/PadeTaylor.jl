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

## Reading monodromy at a distant point

For fixed T use b and ψ=φ(T) as coordinates. Compute W,U,h from the
germ, avoiding a zero of p and the turning points |W|≈1. In a box in
(b,ψ) evaluate just the corrections w,u,g to sin ψ, cos ψ, −2b by
the same rows and the same uniform bounds. Test the map

    b ↦ (g−h)/2,     ψ ↦ arcsin(W−w)

using the π−arcsin branch when U is negative. Require the image
inside the initial box, and the same strict sign of cos ψ+u−W/(3T)
as the measured r′. The true corrections are continuous in the
parameters; iterate the uniformly contractive Volterra equation on
a compact parameter box and use dominated convergence at each finite
t. Brouwer gives a fixed point. At this point the constructed solution
has exactly the measured W and h. For r′ its constraint is a quadratic
with sum of roots −r³, so agreement of the signs of r′+r³/2 selects
the measured root. Check that sign explicitly. Further interval images
can only refine the enclosure of this fixed point.

This determines the Stokes data by the real singular connection formula
and the cubic. To see the identification, a real PII germ has the three
alternatives (1.18–20) of Bothner. The poles here exclude the other
two. Away from the zeros the two sine asymptotics must agree to o(1).
Evaluating along successive periods, any nonzero difference of log
slopes would sweep every phase infinitely often, with change o(1)
per period. Thus the log slopes are equal and the phases agree modulo
2π. In particular the far read is independent of every preceding
pole and of the atlas lineage.

## A certified sequence of consecutive poles

The same bound for the tail starting at T applies everywhere to
the left in z. Require $T>|b|$ and that the sum of all nonleading
row norms plus the tail be less than 1/4 separately for W and U.
Then $φ=t+b\log(12t)+θ$ is increasing,
$|W-\sin φ|<1/4$, $|U-\cos φ|<1/4$. Each whole interval
$|φ-nπ|≤π/4$ above T contains exactly one zero of W: opposite
signs at the endpoints and derivative U of constant sign and
modulus exceeding $1/3$. In the intervening intervals W cannot
vanish. At a zero the constraint gives $U=±1$. The physical
derivative of the reciprocal is −U there so the pole residue is
$(-1)^{n+1}$.

Newton steps are only guesses. For any computed midpoint t in
the phase cell the true root is within
$3(|W_N(t)|+e(T)(T/t)^N)$ by the mean value theorem. Convert
that whole ball to the physical position. The row polynomials are
computed once. In evaluating W and U use Horner in
$e^{-2iφ}/t$, with polynomial argument $e^{iφ}$ and overall
factor $e^{-iφ}$. This includes the cases where φ is large without
an independent trigonometric reduction for every harmonic.

## Joining the Airy levels

For the real Airy solution with k²=1+exp(E) the zeros of the
Fredholm determinant are exactly the real poles, ordered from
the right. In `examples/certified_edge.jl`, at the binary64 value
E=−8+0.07, use interval inertia for levels 1 through 19 and
the above phase argument for cells 19 through 1000. Require the
entire position interval of cell 19 to lie strictly inside the
interval where inertia proves a single crossing at level 19.
Thus the numbering agrees there. Absence of other zeros between
phase cells then identifies all succeeding indices. No spacing
estimate or assumed accuracy of the curve reads enters this step.
It also determines what to compare at the left endpoint, where
point estimates of determinant zeros are ill conditioned.
