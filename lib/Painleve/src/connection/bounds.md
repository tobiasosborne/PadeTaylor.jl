# Reading a Stokes multiplier from two decaying solutions

Use the exterior variable $x=1/λ$. In each ramified or unramified coordinate
the two by two traceless system has the form

    Y′ = λ^(r−1) C(x)/D(x) Y,    D(0)=1,   C(0)=diag(a,−a),   a ≠ 0.

Primes here are λ derivatives. Take the two phases ±φ, with
φ′ = λ^(r−1) b(x), b of degree at most r, including the logarithmic
derivative. Fix log λ on the *lifted* ray. The normalization is H(0)=I in
Y = H exp(φ σ₃). The quantity we need small is the **polynomial**

    E = C H − D H b σ₃ + x^(r+1) D H_x.

Only orders 0 through r have to vanish exactly. Solve these equations
with H₁,…,Hᵣ off-diagonal. At order k the diagonal fixes bₖ (the second
diagonal follows by taking the trace after left multiplication by the
formal inverse, since tr C=0). The off-diagonal divides by ±2a.
Call this polynomial F.

For higher accuracy extend each column h of F. At k>r, set its k-th
off-diagonal coefficient from the off-diagonal equation. Its diagonal
defect e at k determines the previously free diagonal coefficient at
n=k−r. Add c xⁿ times the corresponding column of F to h. By the product
rule this adds just n c in the diagonal at k and nothing below it, so
c=−e/n. Only F needs to be enclosed. Round all the higher corrections as
desired, **then form E again**, dropping only the known zeros through r.
This also avoids interval growth from a long triangular recurrence.

## An exterior error theorem

On a ray λ=ρ w, |w|=1, ρ≥R, choose j with
Re d(φⱼ−φ₃₋ⱼ)/dρ ≤ 0. Check by dominance of the leading real part over
the sum of the moduli of the lower terms at R. Write |P|ᵣ for the sum of
entrywise moduli of the coefficients weighted by R⁻ᵏ, an upper bound on
both row and column norms. Put

    d = 1 − |D−1|ᵣ > 0,       h = |H|ᵣ,
    e = Σ_{k>r} |Eₖ| R^(r−k) / ((k−r)d).

Thus the integral along the whole ray of the norm of
L = λ^(r−1) E/D is at most e. Even a large h is allowed. Indeed
H′ = A H − H φ′σ₃ − L implies (det H)′ = −tr(adj H L), by the
polynomial determinant identity. Hence |det H−1| ≤ h e. Require h e < 1.
Then the integral of the norm of H⁻¹ L is at most m=h e/(1−h e).

Write the decaying column as exp(φⱼ) H v. Its equation has diagonal
part diag(φₖ′−φⱼ′) and perturbation H⁻¹ L. Inward propagation by the
diagonal part has norm at most one. Integrate the perturbation from
infinity with free term the j-th unit vector. The n-fold integral has
norm at most mⁿ/n! by ordered integration. This proves existence,
uniqueness among solutions with this normalization (iterate the
homogeneous equation for the difference), and the absolute error at R

    ‖Yⱼ − exp(φⱼ) H eⱼ‖∞ ≤ |exp(φⱼ)| h (exp(m)−1).

Shrinking the ray to its endpoint uses no unstable outward integration.
The same proof holds on every tail, so this is a chart to infinity.
An adjacent pair of recessive columns gives a canonical basis. Express
the next column in that basis by determinants. Continue around any
intervening finite singularities on the specified side, keeping the
lifts of the rays. The coefficient of the middle column is the multiplier.

## From the ray to a common point

On a finite step λ=c+ℓt, 0≤t≤1, write D(t)Y_t=N(t)Y, clearing
denominators again. Form the Taylor polynomial P of the transfer from I
by coefficient comparison. Now d=|D₀|−Σ_{k>0}|Dₖ| must be positive.
The variation of constants formula and Grönwall give the transfer error

    exp(Σ ‖Nₖ‖∞ / d) Σ ‖[tᵏ](NP−DP′)‖∞ / ((k+1)d).

The low coefficients vanish by construction if computed with enclosures.
Only the last few products need to be formed. Apply the enclosed transfer
to the incoming column. This separates rounding of the recurrence from
uncertainty in the initial value. Interval operations include input and
rounding errors. When the input is a numerical atlas the statement is
conditional on its state error, as for every other chart.
