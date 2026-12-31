# One rule for the tail

Evidence for `docs/adr/kernel-read-domains.md`. "Before" is commit 47dbb42. Both versions are judged
on the same stored jets and points.

| File | Command | Content |
|---|---|---|
| `before.txt`, `after.txt` | `research/evidence/c3/tails/run.sh PROJECT BANK_DIR`, with a checkout of either version as PROJECT | DESIGN §3 at all points of nine sets of functions, both fields, clean and rounded jets, and false reads in `read_domain(e, 1e-10)` |
| `features.txt` | `scripts/cap julia --project=. research/evidence/c3/tails/features.jl` | Flags and errors of poles and zeros at 60 centres of the ℘ lattice, and for random meromorphic functions |
| `rays.txt` | `scripts/cap julia --project=. research/evidence/c3/tails/rays.jl`, with seeds 1 to 3 | The march along a ray against a dense sweep of the estimate |
| `costs.txt` | `scripts/cap julia --project=. research/evidence/c3/tails/costs.jl` | Cost of the read domain in reads |
| `mutations.txt` | `python3 research/evidence/c3/tails/mutate.py` | Mutations against the whole of `test/approximants` |

Sets: `first15`, `holdout`, `confirm`, `audit` and `author` existed before. `fresh` is the set of the
second review. `near` is the nearly symmetric family. `unseen` served as a development set for the last
constants in the rule, so its name is out of date. `final` was written after the last change of a constant and
run once. After that run one step was removed from the rule, a cap on a rising line for Padé. It changes no verdict in
any set.

## What fails

Of 1,200 rows 207 fail before and 53 now. 32 of the 53 passed before. No row has a false read, against 78 rows before.

*Overestimates beyond 100 times.* For Padé, `1/(2-exp(z^3))` (113), `five_powers` (215), `painleve4` (127), rounded `sinh(2z)` (647),
`tanh^3+1e-4` (288) and `1/(cosh+cos)+1e-5` (605) passed before with ratios of 4 to 10. This is a loss and not luck. In the first two all
orders but every third or fifth vanish or are faint. The older version recognised such a lattice and used the order that comes next.
The same step made it blind close to a symmetric centre, and the rule does without it. In `painleve4` the innovations fall faster and
faster at the end, and a line overshoots. `even_with_weak_odd` (277) failed before, with 337.

*Lacunary series.* `lacunary3` and `lacunary4` for Taylor. The last coefficients of a jet to order 30 are at 9 and 27, or
4 and 16. Nothing in it tells that the next is at 81 or 64. `lacunary3` passed before because the older version took the gap for the end.

*No bound.* `exp(10z)`, `cosh_fast` and `two_rates` for tau have an infinite median estimate. The rate of the last ten
coefficients exceeds the inverse depth there. The reads are wrong by 1 to 130 times the function at
these depths. In the inner quarter the estimate is as before.

*Underestimates.* `exp(sin2z)` for Padé covers 87.4 % and passed before. Beyond depth 1.02 the error exceeds the estimate by factors
from 10 to 18. `PI_u0=1e-5_v0=1e-8`, Padé on a rounded Float64 jet, covers 68.3 % against 85.0 %. `wp_half+1e-3`, `1e-6`, `1e-9` at
256 bits for Padé cover 98.6 to 98.9 %, against 0.4 to 2.1 %. None of these has a false read at 1e-10.

*Fast steps.* `essential`, exp(1/(1.2-z)), for Padé at 256 bits. All points are covered. The innovations fall by 2¹⁴ every second
order, and the line overshoots by one step: 1,240 times, against 19,100 before.

*Not a failure of the estimate.* `log(2+cos)` for Padé covers 94.3 % in both versions. At the 57 points the error is 2π up to 7 %. The reference
jumps to another branch of the logarithm there, and the approximant does not. `sqrt` for tau is rejected as a density in both versions.
