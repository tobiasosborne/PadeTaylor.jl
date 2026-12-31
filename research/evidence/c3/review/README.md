# Review of the kernels on inputs their author did not use

```sh
D=research/evidence/c3/review
scripts/cap julia --project=. $D/honesty.jl Float64 clean      # also: Float64 rounded, BigFloat clean, BigFloat rounded
scripts/cap julia --project=. $D/acceptance.jl
scripts/cap julia --project=. $D/cuts.jl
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
