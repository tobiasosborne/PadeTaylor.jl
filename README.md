<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/readme/hero-night.png">
  <img src="docs/readme/hero.png" alt="PadeTaylor.jl. A solution is an atlas of charts. A map of the tritronquée solution of Painlevé I: a wedge of poles, drawn as sea, ends in a flat land where the solution has none.">
</picture>

# PadeTaylor.jl

The map above is one solution of `u″ = 6u² − z`. Every dark spot is a pole. A solver that steps along
a line stops at the first one. This package covers the whole plane, poles included, and says at every point how wrong it may be.

It does so with an **atlas of charts**. A chart is one local approximant that owns its centre, its scale, its disc and its
error, and can be evaluated at any `z`. Solving is growing an atlas until it covers what was asked. Evaluating is reading the
chart a point sits deepest inside. Trust comes from charts agreeing where they overlap.

**[Turn and zoom eleven solutions in the atlas viewer.](https://tobiasosborne.github.io/PadeTaylor.jl/)** It reads the charts in your browser.
**[Read the documentation.](https://tobiasosborne.github.io/PadeTaylor.jl/docs/)** Its examples ran when it was made.

## From an equation and one condition

The *tritronquée* of Painlevé I is the solution with `u ~ −√(z/6)` far out. That condition and the equation are the
whole input.

```julia
using PadeTaylor

equation = ODE((z, u, p) -> 6u^2 - z; order = 2)
condition = Asymptotic(equation, -1 / sqrt(6), 1 // 2)  # u ~ -z^(1/2) / √6
atlas = Atlas(condition; tol = 1e-13)                   # a distance on the Riemann sphere

cover!(atlas, Box(-20.0, 10.0, -15.0, 15.0))            # grow until the box is covered

atlas(-3.0 + 2.0im)                                     # read the solution
chordal_error_at(atlas, -3.0 + 2.0im, 1.0)              # the error stated there
argmax(p -> real(p.location), poles(atlas)).location    # the first pole
atlas(1e6 + 0.0im)                                      # one chart reaches infinity
```

The last four lines give

```
0.007524145824667882 - 0.8413679338301768im
1.5658791711172837e-15
-2.3841687695688165 - 2.97701628643251e-22im
-408.24829046386304 + 0.0im
```

and the atlas has 2107 charts.

## A name and a number

The Painlevé transcendents have names and are read like Bessel functions. This is [lib/Painleve](lib/Painleve/):

```julia
using Painleve

u = hastings_mcleod()
u(-3.2)                                     # 1.259219663893955
u'(-3.2)                                    # the derivative
value_and_error(u, -3.2)
u(-1e6)                                     # 707.1067811865476, from the law at infinity
painleve(PIV(0.3, -0.5), 0, (0.4, 0.2))(1.2)  # the solution with u(0) = 0.4, u′(0) = 0.2
tracy_widom(2)(-2.0)                        # 0.4132241425051225
```

A read on the real line takes about 10 ns. The DLMF has no numerical tables for these functions, so [here are some](docs/tables/README.md).

## A chart states its error

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/readme/charts-night.png">
  <img src="docs/readme/charts.png" alt="The charts that hold the first three poles, as overlapping discs. Beside each centre stand the digits the chart states, from 15.0 to 15.6.">
</picture>

Each circle is a chart that holds one of the first three poles. The number at its centre is the error it states there:
15.0 means 10<sup>−15.0</sup>. Red lines are the phase of `u`, every 30°. They meet at the poles and at the zeros.

The error is a claim, so it is checked. Below, the solution was read at the points of a 400 × 400 grid and compared with an
independent reference, its entire τ function to 36 digits. Darker is worse.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/readme/errors-night.png">
  <img src="docs/readme/errors.png" alt="Two maps of the same square. Left, the error the atlas states, mostly near 1e-15. Right, the true error, lower throughout.">
</picture>

The largest true error is 2.7 × 10<sup>−14</sup>. The largest stated is 6.9 × 10<sup>−14</sup>.

## A pole is a place like any other

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/readme/section-night.png">
  <img src="docs/readme/section.png" alt="A strip of the map with a line AB through four poles, and under it the section along that line, where the modulus of u falls to four trenches without a floor.">
</picture>

Along AB, `|u|` runs to infinity four times. A chart holds `u` as a pair P : Q of polynomials. At a pole Q vanishes and the
pair stays finite, so a chart can contain the pole, and `poles(atlas)` lists them with their residues and errors.
Distances are measured on the Riemann sphere, where ∞ is a point.

## What `main` computes

Each row is a script that prints the comparison. [PLAN.md](PLAN.md) has every target, with what is still open.

| | Computed | Checked against |
|---|---|---|
| [Weierstrass ℘](examples/weierstrass_atlas.jl) | 100,425 of 100,425 poles on 804 × 804, in under a minute on 32 threads | the closed form: positions to 6.6 × 10<sup>−14</sup> |
| [Painlevé I, tritronquée](examples/tritronquee_atlas.jl) | 95,627 poles on 600 × 600 | a reference for &#124;z&#124; < 8, published poles, and proved bounds in the sector without poles |
| [The Airy edge](examples/airy_edge.jl) | 1000 poles of a family of Painlevé II as curves, in 256 bits | zeros of a Fredholm determinant: 7.1 × 10<sup>−36</sup> at all 1000, for E = 1 |
| [Painlevé VI on its Riemann surface](examples/pvi_surface.jl) | 177 sheets, 14,949 double poles, none spurious | Picard's closed form: positions to 1.9 × 10<sup>−15</sup> |
| [Painlevé III, generic](examples/piii_pv_surface.jl) | four turns about the origin, 16,509 poles | a contour integral that counts them: 16509.000000000 |
| [Stokes data of Painlevé I](examples/connection.jl) | the multipliers of the tritronquée, with enclosures | their exact values, 0 and i: 2.7 × 10<sup>−75</sup> |

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/readme/gallery-night.png">
  <img src="docs/readme/gallery.png" alt="Six solutions as blocks cut out of a sea, height as modulus: Painlevé I tritronquée, Painlevé II Airy and rational, Painlevé IV Okamoto and Hermite, and Weierstrass ℘.">
</picture>

These six are in the [viewer](https://tobiasosborne.github.io/PadeTaylor.jl/), and beside them five solutions with many branches, on their Riemann surfaces.

The engine is general: differential equations in the complex plane, through and around their poles, multivalued solutions and
their Riemann surfaces. A numerical method is a way of making a chart, and the atlas does not care which one was used. Padé
approximation of a Taylor jet was the first, and gives the package its name.

## Install

It is not registered. With Julia 1.11 or later, in this order:

```julia
using Pkg
Pkg.add(url = "https://github.com/tobiasosborne/PadeTaylor.jl")                            # the engine
Pkg.add(url = "https://github.com/tobiasosborne/PadeTaylor.jl", subdir = "lib/Painleve")  # the Painlevé transcendents
```

**Status: under construction.** The package was rebuilt from nothing in December 2026, and names still change. The stated
errors are estimates. [PLAN.md](PLAN.md) lists the known cases where one falls short, and making them theorems is under way. The six Painlevé equations
and their special solutions live in [lib/Painleve](lib/Painleve/), which is not finished.

## Start from a clone

This is for whoever arrives knowing nothing about the repository, person or agent. The commands were run on 1 January 2027 in
a fresh clone, with an empty Julia depot and an empty Lean cache, on Linux with Julia 1.13.3 and 12 threads, and the times are
from that run. Four were not: the two installers, and the two full test runs, which the test lanes make on every commit.

You need `git` and Julia 1.11 or later. The proofs in `lean/` also need `elan` and `python3`; elan fetches the version of Lean
that `lean/lean-toolchain` names.

```sh
curl -fsSL https://install.julialang.org | sh                    # Julia, if there is none
curl -sSf https://elan.lean-lang.org/elan-init.sh | sh           # Lean, for lean/ only

git clone https://github.com/tobiasosborne/PadeTaylor.jl         # 210 MB, 90 s
cd PadeTaylor.jl
julia --project=. -e 'using Pkg; Pkg.instantiate()'              # the engine: 80 s
julia --project=lib/Painleve -e 'using Pkg; Pkg.instantiate()'   # the Painlevé library: 4 min
scripts/lean-setup                                               # Mathlib, already built: 5 min, 8 GB under ~/.cache
```

**See it work.** The two blocks of Julia at the top of this page run as they stand, the first in `julia --project=.` and the
second in `julia --project=lib/Painleve`, and print the numbers shown there. The first takes 25 s and the second 4 s. Then a
target, against its closed form:

```sh
julia --project=. -t 12 examples/weierstrass_atlas.jl 8          # 30 s
```

```
  poles in the box: 39 of 39, 5.3 charts per pole
  pole position: largest error 4.2e-16, median 1.9e-16; true/stated at most 0.30
```

Every script in `examples/` says in its first lines what it computes, what it is checked against and how to run it.

**Test it.**

```sh
julia --project=. -e 'using Pkg; Pkg.test()'                          # the engine, all eight groups
julia --project=. -e 'using Pkg; Pkg.test(; test_args = ["core"])'    # one group: 65 s
julia --project=lib/Painleve -e 'using Pkg; Pkg.test()'               # the Painlevé library: 13 min
(cd lean && lake build)                                               # every proof: 65 s after scripts/lean-setup
scripts/validated/prove-tritronquee                                   # Julia writes a certificate, Lean's kernel checks it: 4 min, 15 GB
```

The groups are `approximants`, `atlas`, `core`, `curves`, `geometry`, `makers`, `surfaces` and `validated`; in the lanes each
takes between half a minute and two and a half, and the library's tests 13. `main` may be red: [AGENTS.md](AGENTS.md) says why, and what to do about it.

**`scripts/cap`.** Many commands in this repository begin with `scripts/cap`. It keeps a run on the owner's share of one
machine, CPUs 3 to 31 and 35 to 63 with 100 GB, and gives Julia 12 threads. On a machine without those CPUs it runs the command
as it is and says so. `PT_CAP=off` does the same without the note, and `PT_CAP_CPUS=0-7` names another share. So a command
can be copied as written, or `scripts/cap` can be left out. On the owner's machine it also turns off the work a package does
while it precompiles (`PADETAYLOR_WORKLOAD=0`): installing the library then takes 2 min, and the second block 108 s the first
time and 20 s after that.

**Then read** [AGENTS.md](AGENTS.md): three rules, and below them how the work is organised at the moment and who is doing what.
[PRD.md](PRD.md) has the goal. [PLAN.md](PLAN.md) has every target, what it measured and what is open.

**Not in a clone**, because they are made from it: the viewer's data (`web/export.jl` and `web/export_surface.jl` write
`web/data/`; the published copy is the `gh-pages` branch), the film ([film/README.md](film/README.md); it needs Node, Chrome,
`ffmpeg` and a renderer of frames that lives outside the repository, which `RENDER` names), and the documentation site
(`docs/make.jl` writes `docs/build/`, and `docs/publish` puts it beside the viewer).

## Read

| | For |
|---|---|
| [The documentation](https://tobiasosborne.github.io/PadeTaylor.jl/docs/) | how to use it: solutions by name, poles and zeros, any equation, the tables, and every exported name |
| [PRD.md](PRD.md) | what it is for: the Painlevé transcendents as available as the Bessel functions |
| [DESIGN.md](DESIGN.md) | the concepts, the calculus of charts, the error model |
| [The architecture, in nine pages](docs/padetaylor-architecture.pdf) | how an atlas grows, reads and checks itself, with figures (PDF, 7 MB) |
| [PLAN.md](PLAN.md) | the capabilities, the targets and what each one measured |
| [docs/tables/](docs/tables/README.md) | tables of the Painlevé transcendents: values, poles, zeros, connection constants |
| [lean/](lean/) | the mathematics, machine-checked |
| [web/](web/) | the viewer, and how its data are made |
| [design/package/](design/package/DESIGN.md) | how the figures are drawn |
| [research/prototype/](research/prototype/) | the experiments behind the design |

The previous implementation is in the git history: `35097c8` is the last commit that contains it, under `archive/`
(`git checkout 35097c8 -- archive` brings it back). See also
[the last Julia checkout before the research programme](https://github.com/tobiasosborne/PadeTaylor.jl/tree/91ca1646dadcdd8cfc7124c6f56b5aded7b4c4f3).
The scientific programme that grew out of it lives in
[Spectral Universality](https://github.com/tobiasosborne/spectral-universality).
