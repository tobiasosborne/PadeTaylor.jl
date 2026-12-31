# Review of the kernels on inputs their author did not use

```sh
D=research/evidence/c3/review
scripts/cap julia --project=. $D/honesty.jl Float64 clean      # also: Float64 rounded, BigFloat clean, BigFloat rounded
scripts/cap julia --project=. $D/acceptance.jl
scripts/cap julia --project=. $D/cuts.jl
scripts/cap julia --project=. $D/directional.jl
scripts/cap julia --project=. $D/singularities.jl
```

`honesty.txt` concatenates the four runs. Jets are Cauchy integrals of the
reference function, except for Painlevé I, whose reference is a [120/120] Padé
approximant of a 240-term jet at 512 bits. `clean` keeps the exact zeros that
symmetry puts in a jet. `rounded` perturbs each coefficient by one unit of the
working precision relative to its neighbours, which is what a jet computed at
a rounded centre looks like. Points are uniform in depth and direction. The
verdict is that of DESIGN §3. The last number of a row is the percentage of
points inside `radius_at(profile, 1e-10)` whose error exceeds `1e-9`.

`directional.txt` tests a replacement for the radial profile that needs no
fitted constant. Neighbouring table entries differ by exactly
`c t^(N+1)/(q q̃)`, so `|c t^(N+1)|/|q(t)|²` is a direction-dependent estimate
read off the approximant. At 256 bits it meets both criteria on all eight cases
with a nonzero tail, branch points included. It cannot help the two symmetric
cases, whose stored amplitude is zero because coefficient `N+1` of the residual
vanishes by symmetry. In `Float64` coverage is 100 % on seven of those eight
cases, but the evaluation bound makes the median ratio exceed 100 on six.

## Replaying the review

The text files here preserve the original review at the parent of
`92a7af5`. The current scripts pass the local point to the revised profile.
[Validation](../validation/README.md) records both the earlier runs and
the new output with independent samples. For the directional comparison
the production estimate is now compared with the same denominator model
plus the full evaluation bound. The cut study prints pointwise coverage
and the necessary radial median ratio.
