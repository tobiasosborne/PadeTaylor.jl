# PadeTaylor.jl

A solution is an **atlas of charts**.

A chart is one local approximant that owns its centre, scale, trust radius,
error estimate and sheet label, and can be evaluated at any `z`. Solving is
growing an atlas until it covers what was asked. Evaluating is reading the
chart a point sits deepest inside. Trust comes from charts agreeing where they
overlap. A numerical method is a way of making a chart, and the atlas does not
care which one was used.

The package is a general engine for analytic objects known only locally:
solutions of ODEs in the complex plane, through and around their poles;
multivalued solutions and their Riemann surfaces; algebraic functions.
Padé approximation of a Taylor jet is the first chart maker and gives the
package its name.

**Status: under construction.** The package was rebuilt from nothing in
December 2026. The engine is on `main`: Padé charts that contain their poles,
the atlas, `cover!` on all cores, and charts from a series at infinity.
`PLAN.md` lists what exists and what each target measured. Six solutions can be
turned and zoomed in the [atlas viewer](https://tobiasosborne.github.io/PadeTaylor.jl/),
which reads the charts in the browser.

| Read | For |
|---|---|
| [PRD.md](PRD.md) | what the project is for: the goal and the stretch goals |
| [DESIGN.md](DESIGN.md) | the concepts, the calculus of charts, the error model |
| [PLAN.md](PLAN.md) | the capabilities and what is merged |
| [lean/](lean/) | the mathematics, machine-checked |
| [research/prototype/](research/prototype/) | the experiments behind the design |

The previous implementation is no longer in the tree. It is in the git
history: `35097c8` is the last commit that contains it, under `archive/`
(`git checkout 35097c8 -- archive` brings it back). See also
[the last Julia checkout before the research programme](https://github.com/tobiasosborne/PadeTaylor.jl/tree/91ca1646dadcdd8cfc7124c6f56b5aded7b4c4f3).
The scientific programme that grew out of it lives in
[Spectral Universality](https://github.com/tobiasosborne/spectral-universality).
