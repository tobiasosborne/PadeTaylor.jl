# Poles of the Hastings–McLeod solution

All poles `p` of `hastings_mcleod()` with `|p| < 7` and `Im p > 0`, in the order of `|p|`, to 18 digits, with their residues. The others are their conjugates. None is real.

Every digit is confirmed by the Fredholm determinant of the Airy kernel, `q² = -(log det(1 - k²K))″` with the sign from its resolvent (Tracy and Widom 1994, Bornemann 2010).

Also as [CSV](hastings-mcleod-poles.csv). Made by `examples/tables.jl hastings-mcleod-poles`.

| # | Re p | Im p | residue |
|---:|---:|---:|---:|
| 1 | -0.261162522461811376 | 2.92655267342821717 | -1 |
| 2 | 0.774261111910659538 | 4.31701418694804560 | 1 |
| 3 | -1.54545231082730863 | 4.79525173450970253 | -1 |
| 4 | 1.58086276804011971 | 5.49280470019350033 | -1 |
| 5 | -0.528080442245906428 | 5.99556922184049507 | 1 |
| 6 | -2.53949542896748698 | 6.33708513477209322 | -1 |
| 7 | 2.27608024283946453 | 6.54652433431065920 | 1 |
