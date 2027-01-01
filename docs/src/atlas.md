# Any equation

The engine below the Painlevé functions is general. An equation and a condition make an atlas.

```@example atlas
using PadeTaylor

equation = ODE((z, u, p) -> 6u^2 - z; order = 2)
condition = Asymptotic(equation, -1 / sqrt(6), 1 // 2)   # u ~ -√(z/6)
A = Atlas(condition; tol = 1e-13)
cover!(A, Box(-6.0, 6.0, -6.0, 6.0))
```

```@example atlas
A(-3.0 + 2.0im), chordal_error_at(A, -3.0 + 2.0im)
```

Charts that overlap are compared with each other. This counts the overlaps, and those where two charts differ by more than they state:

```@example atlas
ds = defects(A)
length(ds), count(d -> !d.matches, ds)
```

The concepts are in `DESIGN.md` in the repository.
