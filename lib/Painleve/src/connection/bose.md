# The McCoy–Tang Bose gas connection for PV

Use the real ξ>1 branch, in the normalization of
[the σ equation and connection formulas (54), (57–60)](https://arxiv.org/abs/1111.2972).
The equation and initial condition are

    x²σ″²/4=(σ−xσ′+1)(σ′²−σ+xσ′),   σ=−x²/3+ξ x³/(6π)+…

Differentiate and cancel σ″ by analytic continuation. The result is

    x²σ‴+xσ″−4σ′=2x+4x(σ−xσ′)+4(σ−xσ′)σ′−2xσ′².

The divisor of the coefficient at degree j is j(j−3)(j+1). The
independent small-x integration uses this recurrence and neither
connection parameter.

Write a=log(ξ−1)/π, c=(a²−1)/2, σ=ax+c+W and
φ=x+a log(2x)+π/2−2 arg Γ(1/2+ia/2). At infinity

    W = [ (a²−1) sin(2φ) + 2a cos(2φ) − a(a²+1) ]/(4x) + O(x⁻²).

There is a factor of two to check in transcriptions of this formula.
Inserting W=(A sin(2φ)+B cos(2φ)+C)/x in the **undifferentiated**
equation gives 4(A²+B²)=(1+c)², so B²=a²/4. The positive sign of
B/a is checked numerically from both sides of ξ=2.

## The extension and error on the whole ray x≥X

The differentiated residual is

    W‴+4W′ + (W″−4W+8aW′+6W′²+2)/x − 4(1+c+W)(a+W′)/x².

Expand W in x⁻ⁿ exp(2ikφ), |k|≤n. A derivative contributes 2ik
in row n and 2ika−n in row n+1. In row n all frequencies except
k=0,±1 have divisor 8ik(1−k²). In row n+1 the three remaining
divisors for row n are −4(n+1) at zero and 8(n−1) at ±1. The
first row given above cancels the three compatibility equations.
After row N the polynomial residual thus starts at N+1. Integrate
the absolute coefficient sums from X to infinity to obtain B.

The inverse of ∂³+4∂ with vanishing data at infinity has kernels for
the three state entries bounded by 1/2,1/2,1. Indeed solve first for
W′ with the sine kernel and integrate once. Use max norm on the
three components with weight (x/X)^N. If P,Q bound |W|,|W′| for
the finite sum (absolute coefficient sums at X) plus 2B, the Lipschitz
constant of the resulting equation for the correction is bounded by

    [5+8|a|+12Q+4(|a|+Q+|1+c|+P)/X]/N.

The factor 1/N comes from integrating x⁻¹(X/x)^N. Require the bound
below 1/2. Then the ball of radius 2B is preserved and the solution
there is unique. The original first integral is constant and has
limit zero by the first-row identity. This proves an exterior solution
with this expansion. The comparison with the independently integrated
regular solution tests the connection parameters.
