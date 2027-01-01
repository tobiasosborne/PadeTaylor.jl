# The connection of the Ablowitz–Segur solutions

The solution of `q″ = xq + 2q³` with `q ~ k Ai(x)` as `x → +∞` is `q(-x) = d x^(-1/4) cos(2/3 x^(3/2) - 3/4 d² log x + φ) + O(1/x)` on the other side, with

    d² = -log(1 - k²)/π,    φ = -3/2 d² log 2 + arg Γ(i d²/2) + π/4    for k > 0.

For `-k` the phase differs by `π`. In the library: `ablowitz_segur_connection(k)`.

Every digit is confirmed by the waves of the solution itself, read from its state at `x = -20`, which comes from the Fredholm determinant of the Airy kernel.

Also as [CSV](connection-ablowitz-segur.csv). Made by `examples/tables.jl connection-ablowitz-segur`.

| k | d | φ |
|---:|---:|---:|
| 0.1 | 0.0565607749384405 | -0.789647646034822 |
| 0.2 | 0.113991422613887 | -0.802658414400905 |
| 0.3 | 0.173262868637244 | -0.825273261959038 |
| 0.4 | 0.235580998422650 | -0.859109726413080 |
| 0.5 | 0.302608737050409 | -0.906997515935028 |
| 0.6 | 0.376905288955920 | -0.973954121847553 |
| 0.7 | 0.462960287834566 | -1.069611553963103 |
| 0.8 | 0.570264580980998 | -1.215673469362011 |
| 0.9 | 0.727067508162254 | -1.480445139802449 |
| 0.95 | 0.860810378339696 | -1.750627409512320 |
| 0.99 | 1.11661593183312 | -2.359979256458258 |
