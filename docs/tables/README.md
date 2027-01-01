# Tables of the Painlevé transcendents

The values come from the functions of the library in `lib/Painleve`. Every printed digit has been compared with a value computed in another way, which each table names. For most tables that is an oracle with no code in common with the library. Two use parts of it: the connection table its recurrences for the waves, and the table of the rational solutions its exact polynomials and root isolation. The atlases and the connection formula that they check do not enter. In every table the last one may be off by one unit. `examples/tables.jl` makes the tables and fails if a digit is wrong.

- [The Hastings–McLeod solution of Painlevé II](hastings-mcleod.md)
- [Ablowitz–Segur solutions of Painlevé II](ablowitz-segur.md)
- [The tritronquée solution of Painlevé I on the real line](pi-tritronquee.md)
- [Poles of the tritronquée solution of Painlevé I](pi-tritronquee-poles.md)
- [Zeros of the tritronquée solution of Painlevé I](pi-tritronquee-zeros.md)
- [Poles of the Hastings–McLeod solution](hastings-mcleod-poles.md)
- [The Tracy–Widom distributions](tracy-widom.md)
- [Moments and quantiles of the Tracy–Widom distributions](tracy-widom-moments.md)
- [Values of the named solutions at the origin](constants.md)
- [The connection of the Ablowitz–Segur solutions](connection-ablowitz-segur.md)
- [Poles of rational solutions of Painlevé II and IV](rational-poles.md)
