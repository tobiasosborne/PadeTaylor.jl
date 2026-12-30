# Prototype results

Exploratory Python (numpy, mpmath; float64 unless stated; Taylor jets of order
30) written on 2026-12-30 and 2026-12-31 to test the design before any Julia
existed. It is evidence for `DESIGN.md`, not code to port: the scripts are
terse, unreviewed and untested. Timings are pure Python and mean nothing.

Run everything from this directory.

| Script | Command |
|---|---|
| one-step kernel comparison | `python3 kernels/tau_vs_pade.py` |
| cover-driven front on ℘ | `python3 atlas/run_wp.py atlas` |
| honesty of overlap defects; first Painlevé I runs | `python3 atlas/run2.py atlas pathnetwork` |
| tighter germination on Painlevé I | `python3 atlas/run3.py atlas pathnetwork` |
| germs only from valley charts | `python3 atlas/run4.py atlas pathnetwork` |
| where the errors and the stall are | `python3 atlas/run5.py atlas pathnetwork` |
| read radius near the germination radius | `python3 atlas/run6.py atlas pathnetwork` |

`pathnetwork/` holds an independent researcher's scripts: a
Fornberg–Weideman-style random tree (`seeds.py`), the tau recurrence
(`tauwalk.py`) and studies of other equations.

Test problems.

- **℘**: `u″ = 6u²`, the Weierstrass function with `g₂ = 0`, `g₃ = 2`, pole at
  `z = 1`, hexagonal lattice with nearest-pole spacing 2.726. Exact reference
  by lattice reduction and the Laurent series.
- **PI**: `u″ = 6u² + z`, `u(0) = 0`, `u′(0) = 1.8518`, on `[−40, 40]²`,
  sampled on the integer grid (6,561 points). Reference: the random tree with
  step 0.3, seed 1. A second tree (seed 2) agrees with it to `1e-6` at every
  grid point, median difference `2e-11`.

Error measure: `|a − b| / max(1, min(|a|, |b|))`.

## 1. One step: Padé against the tau quotient (`tau_vs_pade.py`)

One jet at `z = 0`, read at a step `h` in several directions; `R = 1` is the
distance to the nearest pole.

| `h / R` | Padé(15,15) | tau quotient |
|---|---|---|
| 0.5 | `1e-16` | `1e-16` |
| 1.0 | `6e-13` to `2e-12` | `3e-15` to `1e-14` |
| 1.25 | `3e-10` to `6e-10` | `1e-13` to `7e-12` |
| 1.5 | `4e-8` to `6e-8` | `3e-10` to `1e-9` |

In 60-digit arithmetic the Padé error at `h = R` stays `6e-13`, so it is
truncation, not conditioning; the tau error drops to `1e-20`. The pole is
located to `4.6e-7` by the Padé denominator (a split root pair instead of a
double root) and to `3.3e-16` by the tau zero. The plain Taylor polynomial is
useless from `h = R`.

## 2. Cover-driven front on ℘ (`run_wp.py`, `run2.py`)

Front: candidates on a ring at `g` chart radii from each chart; a candidate is
added only if its predicted disc extends the cover; chart radius from the root
test on its own jet; points read from the chart they sit deepest inside, out to
1.15 radii. Box 60 × 60, about 560 poles, 20,000 random sample points.

| Kernel | `g` | Charts (per pole) | Covered | Error median / 99 % / max |
|---|---|---|---|---|
| tau | 0.6 | 5,009 (9.0) | 99.99 % | `3e-14` / `3e-13` / `1e-11` |
| tau | 0.8 | 3,801 (6.8) | — | `2e-13` / — / `9e-11` |
| tau | 1.0 | 2,887 (5.2) | — | `2e-11` / — / `7e-9` |
| Padé | 0.6 | 4,841 (8.7) | — | `5e-12` / `2e-9` / `3e-5` |
| Padé | 0.8 | — | — | `6e-9` median |
| Padé | 1.0 | — | — | `1e-5` median |

An earlier rule (skip a candidate only when it lies in the core of an existing
chart) produced 5,737 charts for 140 poles on a 30 × 30 box, crowding toward
the poles, and overflowed with the tau kernel.

**Is overlap disagreement an honest error signal?** (`g = 0.6`, quantiles 50 /
90 / 99 / max)

| | true germ error | overlap defect at build time | true field error |
|---|---|---|---|
| tau | `1e-14 / 3e-14 / 6e-14 / 1e-13` | `9e-16 / 1e-14 / 4e-14 / 1e-13` | `2e-14 / 7e-14 / 2e-13 / 3e-12` |
| Padé | `2e-12 / 5e-12 / 1e-11 / 3e-11` | `7e-14 / 2e-12 / 3e-11 / 9e-10` | `3e-12 / 1e-11 / 4e-9 / 5e-6` |

Defects between charts that share ancestry catch the worst errors within about
a factor of ten and underestimate the typical error.

**Two atlases built differently** (germ taken from the chart the point is
deepest in, against the chart of shallowest lineage) disagree with almost
exactly the true error distribution:

| | disagreement between the two | true error |
|---|---|---|
| tau | `4e-14 / 1e-13 / 4e-13 / 4e-12` | `3e-14 / 1e-13 / 3e-13 / 5e-12` |
| Padé | `5e-12 / 6e-11 / 1e-8 / 8e-6` | `5e-12 / 5e-11 / 2e-9 / 8e-6` |

## 3. Painlevé I (`run2.py`, `run3.py`)

"Off" means differing from the reference by more than `1e-6`.

| Method | Nodes | Off: all / left half / right half | Uncovered |
|---|---|---|---|
| random tree, step 0.3, seed 2 | 22,732 | 0.0 % / 0.0 % / 0.0 % | 0 |
| random tree, step 0.5, seed 1 | about 11,400 | 4.1 % / 8.1 % / — | 0 |
| random tree, step 0.5, seed 2 | about 11,400 | 14.8 % / 29.6 % / — | 0 |
| front, Padé, `g = 0.6`, deepest | 31,278 | 21.9 % / 35.7 % / 8.4 % | 0.09 % |
| front, Padé, `g = 0.6`, shallowest | 28,875 | 14.9 % | — |
| front, tau, `g = 0.6`, shallowest | 29,471 | 4.7 % / 6.4 % / 3.0 % | — |
| front, tau, `g = 0.8`, shallowest | 23,926 | 58.7 % | — |
| front, Padé, `g = 0.5`, shallowest | 33,017 | 1.0 % / 1.7 % / 0.3 % | 0.18 % |
| front, tau, `g = 0.5`, shallowest | 33,571 | 0.5 % / 1.1 % / 0.0 % | 0.12 % |
| front, tau, `g = 0.5`, deepest | 38,300 | 0.4 % | 0.09 % |
| front, Padé, `g = 0.4`, deepest | 37,657 | 1.4 % | 0.21 % |
| front, Padé, `g = 0.4`, shallowest | 23,241 | 1.8 % of what was covered | **36.6 %** |
| front, tau, `g = 0.4`, shallowest | — | — | **36.6 %** |

The chart radius adapts by itself: median 0.93 for `|z| < 10`, 0.69 for
`20 < |z| < 30`, 0.59 for `|z| > 40`.

Two differently built atlases again reproduce the true error: Padé `g = 0.4`
against tau `g = 0.4` disagree at 1.9 % of points (truly off: 1.8 %); tau
`g = 0.4` shallowest against tau `g = 0.5` deepest, 1.3 % (truly off: 1.2 %).

## 4. Where the errors and the stall are (`run5.py`)

For the `g = 0.5` fronts, the fraction of points off, by how deep the point
sits in the chart it was read from:

| Depth `|z − c| / R` | Padé: points, off | tau: points, off |
|---|---|---|
| 0 to 0.5 | 4,607, 0.00 % | 4,618, 0.00 % |
| 0.5 to 0.8 | 1,504, 0.53 % | 1,503, 0.33 % |
| 0.8 to 1.0 | 386, 12.2 % | 393, 7.9 % |
| 1.0 to 1.15 | 52, 23.1 % | 39, 0.0 % |

Every point read within half a radius is right. The errors are read errors in
the outer part of charts, not errors inherited through germs. The fraction off
is also higher near the origin (2.6 to 3.9 % for `|z| < 10`) and in the two
sectors centred on 144° and 216° (0.8 to 1.9 %).

The stall at `g = 0.4` leaves exactly those two sectors uncovered (86.9 % of
each), with the front stopped at charts of radius 1.5 to 1.8, about twice the
radius found in the pole fields. A candidate at `0.4 R` whose predicted
clearance is below about `0.7 R` has a predicted disc that lies wholly inside
its parent's 1.15-radius read disc, so the no-gain rule discards it. This is
arithmetic on the rule, and it was not confirmed by a further run.

Both findings point at the same fault in the prototype: a read domain of a
fixed 1.15 radii is too generous. This is rule G6 of the design.

## 5. Germs only from charts centred in the valleys (`run4.py`)

Charts whose centres are not among the best-cleared candidates become leaves
and may not seed children. On ℘ this works: 6.3 to 7.4 charts per pole, worst
germ error `9e-14` (Padé, `g = 0.5`) and `1e-13` (tau), field error for tau
median `2e-14`, maximum `3e-12`. On PI the front stalls almost at once (77 to
97 % uncovered for `g ≤ 0.6`). Not pursued.

## 6. Read radius near the germination radius (`run6.py`)

Not completed. The run (read radius 0.6 to 0.8 chart radii with germs within
0.4 to 0.6) was killed by a session restart before it printed anything. Its
question, whether an error-defined read domain removes both the outer-chart
errors and the stall, is left to capability C6, in Julia.

## What the prototype does not show

- That the front beats a fine random tree in accuracy per chart on Painlevé I.
- Any error-controlled choice of read or germination radius. All radii above
  are fixed multiples of the chart radius.
- Anything about spines, asymptotic charts, sheets, or precision above float64
  (except the one-step study).
