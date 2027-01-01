# Poles of the tritronquée solution of Painlevé I

All poles `p` of `pi_tritronquee()` with `|p| < 11.5` and `Im p ≥ 0`, in the order of `|p|`, to 20 digits. The others are their conjugates. Each is double with no residue, `u = 1/(z - p)² + p/10 (z - p)² + …`, and the last column is the coefficient of `1/(z - p)²`.

Every digit is confirmed by a zero of `τ`. Every digit is confirmed by the Taylor series of the entire function `τ`, `u = -(log τ)″`, whose start comes from the series at infinity with proved bounds (`examples/oracles/tritronquee.jl`).

Also as [CSV](pi-tritronquee-poles.csv). Made by `examples/tables.jl pi-tritronquee-poles`.

| # | Re p | Im p | leading |
|---:|---:|---:|---:|
| 1 | -2.3841687695688166393 | 0 | 1 |
| 2 | -4.0710555231722880539 | 1.3355512151756707995 | 1 |
| 3 | -5.6646029142391148443 | 0 | 1 |
| 4 | -5.5735652147693158427 | 2.4891629709846056657 | 1 |
| 5 | -7.1092123017822449553 | 1.1631825053129741524 | 1 |
| 6 | -6.9716515890919933299 | 3.5481447390519214857 | 1 |
| 7 | -8.5135237965220638528 | 0 | 1 |
| 8 | -8.4654649695242281969 | 2.2328748115964862232 | 1 |
| 9 | -8.2981035639509707786 | 4.5450196755669948098 | 1 |
| 10 | -9.8388105357082274504 | 1.0726725717773387898 | 1 |
| 11 | -9.7592618126267105965 | 3.2401011992980205339 | 1 |
| 12 | -9.5706420819954996602 | 5.4964414283865550850 | 1 |
| 13 | -11.139362020902625926 | 0 | 1 |
| 14 | -11.107486509807348706 | 2.0839949386591184529 | 1 |
