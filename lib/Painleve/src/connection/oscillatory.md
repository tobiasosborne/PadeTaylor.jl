# A two-real-parameter chart to negative infinity for PII(0)

Write q(−x)=x^(−1/4) W(t), t=2 x^(3/2)/3. Then

    W″+W = 4W³/(3t) − 5W/(36t²).

Given a real amplitude d and phase θ take b=d²/2,
φ=t−b log(3t/2)+θ. Expand in t⁻ⁿ exp(ikφ), with coefficients
a[n,k], odd |k|≤2n+1. The first row is d cos φ. Each derivative
multiplies by ik plus a term one order lower with factor −(n+ikb).
Consequently at order n and frequency k the residual is

    (1−k²) a[n,k] − 2ik(n−1+ikb) a[n−1,k]
      + ((n−2+ikb)(n−1+ikb)+5/36) a[n−2,k] − (4/3)(a³)[n−1,k].

Take missing coefficients to be zero. At n=1 the two resonances
cancel by the choice of b. For each n≥1 solve all nonresonant
coefficients first. At order n+1 the equations for frequencies
1,−1 determine a[n,±1]. Their diagonal entries are −d²∓2in,
the other entries −d². The determinant 4n² never vanishes.
The resulting real approximation P has zero residual through order N.

## A tail for the function and derivative on the entire real ray

At t≥T>0, write Aₙ=Σₖ|a[n,k]| T⁻ⁿ. Sum absolute majorants of all
remaining terms of the displayed residual weighted by T^(1−order),
and divide by N to get B. The remaining terms are the first derivative
correction of row N, the second correction of rows N−1 and N, and
the cubic products with row sum at least N. Hence the integral from t
to infinity of the residual in absolute value is ≤B(T/t)^N.

Look for W=P+h in the ball |h(t)|≤2B(T/t)^N. Invert ∂²+1 by integrating
against sin(s−t) from t to infinity. In the corresponding weighted
supremum norm the Lipschitz constant is at most

    [4(Σ Aₙ+2B)² + 5/(36T)] / N.

Require this to be less than 1/2. Then this integral map preserves the
ball and is contractive. Differentiating gives the same estimate for h′,
since the differentiated kernel is bounded by one and the boundary term
vanishes. Conversely a solution with both such errors solves the integral
equation, since a decaying free oscillator is zero. This proves the tail
for the solution selected by the expansion. It uses no estimate for the
first omitted term or distance to a neighbouring singularity.
