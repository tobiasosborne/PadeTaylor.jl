# Brief: the launch design package of PadeTaylor.jl

## The owner's words, verbatim

> ok we gotta launch this baby in style. What we already have is so much better than anything else. I want to create a complete "launch" design package. I just created a design-package skill. Please launch an opus 5.6 subagent to orchestrate the creation of the design package. It needs some initial influences. I would say research the era of painleve, geography, artistic movements, also explore the design direction of clean, beautiful minimal cartography, not black and white, add a third accent colour with stylus thin ink (red?)

> (i mean he came forom a line of lithographic draughtsmen! that is too good!)

On the proposed leads and the audience, 2027-01-01 (relayed: "which three leads", with the recommendation to take the three
proposed, and "whether the audience is right"):

> yes and yes. go for it

The night of 2027-01-01, before any candidate had been shown to him:

> Once the launch packages land use the first one based on atlas sheets to design a rich engaging readme, use the design language to build custom shaders to style the github pages 3d vis. And create a print document of some 5-10 pages with the typefaces and images explaining the architecture and functioning of the library. (Do keep the other leads going, we can always change later if i like them more.)

> push and commit regularly

## The choice

**Lead: the atlas sheets** (`candidates/finlande`: *Atlas de Finlande*, 1910, with the Monaco bathymetric chart, 1905; support:
Marey). It is the owner's choice, made in advance in the words above. He had seen the board of references, not the candidates.
The other two leads are kept whole, with their renders, so that he can change his mind.

**No grafts yet.** To offer him, one feature each:

- from `candidates/lithographe`: the proof, one ink at a time, as a control of the viewer and as the order of the film.
- from `candidates/simultane`: to be named when it is built.

**What is published where** (decided by Fable, who runs the project, not by the owner): the package, the pointer in `AGENTS.md`
and the things built from the package go to `main`. This brief, `DIRECTION.md`, the collections, the candidates and `CHECKS.md`
stay on the branch `t3/launch-design-package`, because they hold his words as he typed them.

## Subject

PadeTaylor.jl computes the Painlevé transcendents in the complex plane. A solution is an **atlas of charts**: overlapping
discs, each with its own local formula and its own stated error. What is launched is the goal in `PRD.md`: these functions
as available as Bessel functions.

What the design must be able to draw, whatever its lead: a complex function. Its modulus runs from a zero to a pole. Its
phase is cyclic. A pole is a point with a residue. Charts are overlapping discs, and each has an error.

Audience (confirmed by the owner): people who use special functions, integrable systems and random
matrices; numerical analysts; Julia users.

Media: landing page and WebGL viewer, README and documentation, announcement as a PDF, figures of pole fields, a short film,
cards for social media and slides.

## Mockup brief, the same for every candidate

The tritronquée solution of Painlevé I. Data: `design/data/tritronquee.json` (poles, box, measured
numbers), `tritronquee.atlas.bin` (the charts, read with `web/atlas.js`) and `tritronquee.err.bin` (stated and true error on a
200 × 200 grid, layout in `web/export.jl`). Every figure is computed from them.

Two runs are quoted. Do not mix their numbers.

- **The sheet** (the data file): the box [−21, 9] × [−15, 15]. 2234 charts, 10 of them from the series; 124 of 124 poles;
  160,000 reads within 2.73e-14 of an independent reference; 37,822 overlaps, none above its stated error; tolerance 1e-13.
- **The large run** (quote only, no data file): 600 × 600, 95,627 poles in 90 s.

Text to use, cut but not invented upon:

> **PadeTaylor.jl.** The tritronquée solution of Painlevé I, from the equation and one condition.
> u″ = 6u² − z, u ~ −√(z/6)
>
> A solution is an atlas of charts. A chart is one local approximant that owns its centre, its scale and its error, and can be
> evaluated at any point. Solving is growing an atlas until it covers what was asked. Evaluating is reading the chart a
> point sits deepest inside. Trust comes from charts agreeing where they overlap.
>
> In the sector |arg z| < 4π/5 the solution has no poles far out, and one chart holds it out to infinity. The other sector is
> filled with poles. The first is at z = −2.38416876956882. Each is a double pole.

- **Print**: one page of an announcement, with the field of 124 poles as its figure, the text and the numbers of the sheet.
- **Screen**: the opening of the landing page, 390 to 1440 px, with one working interaction on the real atlas.
- **Film**: one frame of the surface, or of the atlas growing, at 1920 × 1080.

The owner's vetoes are in `TASTE.md` of the design library.
