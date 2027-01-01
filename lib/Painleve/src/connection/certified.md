# A proof along the continuation tree

`CertifiedContinuation` starts with a point z₀ and balls for
(u,u′) at z₀. Each child receives an enclosure at a point of its
parent's disc. The differential equation determines the solution
there by uniqueness. Induction therefore proves all the claims for
the same initial state along the indicated paths. On a domain with
fixed punctures one must keep track of the lifted paths. Agreement
of two sheets is never assumed.

The ordinary charts use Y=(u,u′). Near a movable pole the maker
uses the analytic coordinates of [pole_disc.md](pole_disc.md).
The choice between the two signs is a conditioning heuristic. Both
coordinate changes are identities wherever their denominators
and chosen square roots are regular. Either one gives a proof
when its enclosure succeeds. The reflected PI used for the named
tritronquée takes d=−z and a=−1 in the first pole system.

## Polynomial defect discs

Use the physical variable t=z−z₀. Any two finite polynomials P
are admissible. In particular we may take the coefficients of a
rounded ordinary jet and make no assumptions about its truncation
or rounding error. Suppose Y′=F(z,Y). On |t|≤R use the tube
|Yᵢ−Pᵢ(t)|≤b. Bound its coordinates by boxes centred on Pᵢ(0)
with radii b+Σ_{k>0}|Pᵢₖ|Rᵏ. Evaluate the field in these boxes
with first derivatives by the product and chain rules. A failed
division precludes using this tube. This also checks holomorphy.

At the same time substitute the polynomials into F using rational
arithmetic in the polynomial ring over complex balls. In each
component write the result as A/B. Put ‖C‖=Σ|Cₖ|Rᵏ. Check that

    D = |B₀| − Σ_{k>0}|Bₖ| Rᵏ > 0.

Then the defect |P′−F(z,P)| is bounded by ‖P′B−A‖/D. Subtract
the two polynomials before taking absolute values. This retains
cancellation of all the terms matched by the jet, even with a
large initial state or a varying denominator.

Choose positive weights w₁,w₂ and use max |Yᵢ|/wᵢ. Bound the
Lipschitz constant L in this norm by the largest of the weighted
row sums Σⱼ |∂ⱼFᵢ| wⱼ/wᵢ. Let E be the maximum over i of
(initial discrepancy + R times defect bound) divided by wᵢ.
Along every radial segment the integral inequality for Y−P gives

    |Yᵢ−Pᵢ| ≤ wᵢ E exp(L R).

Require these bounds strictly below b. A first exit is impossible
and compactness inside the regular domain guarantees extension
to the closed disc. More explicitly, on each smaller disc of
existence the derivative is bounded by the tube, giving limits
at every boundary point. The regular analytic initial value
theorem there extends the common solution, by uniqueness on
intersections. At a pole chart the solution extended here is
the regular coordinate pair. Its first derivative lies in the
range of F₁ on the tube. This gives the derivative test in
pole_disc.md directly, including the error of the approximant.
If the constant coefficient of q dominates its variation and
error we can exclude a pole without the derivative test. This
also allows continuation across ordinary stationary points.
For a reciprocal ball r the homogeneous read has error at most
s² times its radius at scale s. For a finite nonzero rounded
scalar read u, also bound s² times the distance from 1/u to
every point of r and take the larger of the two bounds.

The proof uses the actual received germ errors in the initial
discrepancy. No statistical independence, geometric tail prediction
or overlap test enters. State reads evaluate P on the requested
input box and add the two error bounds before undoing any change
of coordinates. Midpoint extraction includes its rounding in the
radius. Loss of precision can stop growth. A proof from a rounded
initial value encloses that initial-value problem. To identify a
named transcendental solution, its initial enclosure needs its
own proof.
