# The design of PadeTaylor.jl

**The idea.** A solution is surveyed like a sea. Where one formula is enough the page is flat land, and the words stand on it.
Where the poles begin it becomes water, sounded chart by chart in steps of teal, down to a trench at every pole. One line drawn
across the map falls through the lower half of the sheet as a section, by the same measure.

**Lead.** The map plates of an atlas of Finland (1910) and of the first general chart of the ocean floor (1905). **Support.**
Instruments that draw a line in time (1878). Each rule ends with its source: `finlande/T3` is a trait of that collection, which
is kept with the launch design work and not on `main`. No grafts.

**Files.** `tokens.css` holds every colour and face. `marks.js` draws every figure. `base.css` and `print.css` set the page.
`shaders/` has the surface. `specimen.pdf` shows all of it in use. `specimen.html` needs the exported data in `web/data`
(`web/README.md`).

## Composition

- **R1** One map wins. It takes at least half of the first page, screen or frame, and it is turned or cropped so that the tip of the pole field points into the land that carries the words. ← finlande/T2, finlande/T12
- **R2** The map keeps one scale and leaves the sheet where the solution goes on. It has no box. ← finlande/T1
- **R3** A framed plate is for comparison, and it comes in twos or more: same outline, same scale, each with its own key. Where the form is longer than the field the frame opens for it. ← finlande/T6, finlande/T1
- **R4** Under a map stands the section along a line of that map, at the same scale across. Trenches run off the foot of the sheet. ← finlande/T8
- **R5** An inset is cut to the slope of the coast, 54° from the axis, and overlaps the land, never the sea. ← finlande/T12, subject: the sector ends at 4π/5
- **R6** The map is turned when that packs better: on paper and on a phone −Re z is up. The figures on the graticule say so. ← finlande/T12
- **R7** Text stands in short columns side by side, 62 to 88 mm wide, never one block across the page. Margins are 14 mm on A4 and A3, 20 px on a phone, 48 px on a screen. ← finlande/T11
- **R8** One quiet page in any document of six or more: words in a row at 38 % of the height, and nine tenths bare. ← finlande/T11
- **R9** Neighbouring pages differ in ground: land, sea, plates, soot. ← finlande/T2, finlande/T13

## Type

- **R10** Titles: Work Sans 650, 28 pt at most in print and 44 px on screen, sentence case, ended with a full stop. Under it one line of capitals at weight 500, tracked 0.085 em, then half-bold lower case. A title is wide and not large; the map is large. ← finlande/T9
- **R11** League Gothic for a line that must fit a column: table heads, cards, a running head. Capitals, never under 11 pt. ← finlande/T9
- **R12** Reading text: Old Standard, 10.4 on 14.6 pt in print, 19 on 28 px on screen, flush left. Mathematics is set in the same face, in MathML with its maths font. ← finlande/T11, finlande/T14
- **R13** A number read off the solution: Besley italic 500, beside its dot or at the end of its row. ← finlande/T4, finlande/T9
- **R14** Code: Xanh Mono, 9 on 13 pt in print, 15 on 23 px on screen, on the bare ground, between two hairlines. Comments in the red of text. The face sets ¹ ² ³ on the baseline, so `tokens.css` takes those three from the fallback. ← need: code is read by column, and the sheets have none
- **R15** A region is named by letters spread along it: Old Standard bold capitals, over the graticule, to the length of what they name. ← finlande/T10
- **R16** Labels, keys and captions: Work Sans 600, 7.6 pt in print and 13 px on screen. Nothing smaller, exponents apart. ← need: legible at arm's length

## Colour

- **R20** Land is flat apricot and it is the ground on every medium. On a map of the tritronquée it means: here u is −√(z/6) to 1 part in 100. On a solution with no such sector there is no land, only page. ← finlande/T2
- **R21** The ink is a brown grey, never black. On land it reads at 8.7 to 1. At night the lines and figures on land turn pale; those on the sea stay dark. ← finlande/T9
- **R22** Modulus is depth: seven steps of one teal, at ½, 1, 2, 4, 8 and 16, never a ramp. A thin darker line stands on each step, and the tint is ruled. ← finlande/T3
- **R23** One red for one thing: where u is real, and the poles, where those lines meet. The same red, darker, may set a phase in degrees and a comment in code. Never a button, a rule or an emphasis. ← finlande/T4
- **R24** Error is height: seven steps of brown, half a decade each from 10⁻¹⁶. Teal and brown never stand in one plate. ← finlande/T3, finlande/T6
- **R25** What no chart has reached is flat grey, and says so. ← finlande/T2
- **R26** The night scheme, for dark pages and for bands in a film: soot, with land in the brown grey, the trace and the text in the palest tint, and a brighter red. The sea keeps its seven steps; nothing is inverted. ← finlande/T13

## Marks

- **R30** The sea: fills first, then ruled tint at 0.075 of a unit, then the lines of the steps at 0.12 mm. `sheet.ground` ← finlande/T3
- **R31** The coast: a line of 0.25 mm in ink round the land. `sheet.ground` ← finlande/T2
- **R32** Real u: red, 0.4 mm, solid where u > 0 and dashed where u < 0, laid last. `sheet.real` ← finlande/T4
- **R33** Close up, all twelve phases: between the two heavy lines thin ones every 30°, solid where Im u > 0 and dotted where Im u < 0, so that the turn of the phase can be read. Only where a unit is wider than 15 mm or 70 px. `sheet.fan` ← finlande/T4, subject: the phase is cyclic
- **R34** A pole is a red disc of 1 mm, on the crossing of its lines. Where two kinds of simple pole must be told apart, one is an open ring. A zero has no mark: it is the pale hole. `sheet.poles` ← finlande/T7
- **R35** A chart is its disc, to scale, lightly veiled, with its rim in ink. Overlaps are left as they fall. At its centre stand the digits it states. `sheet.charts` ← finlande/T7, finlande/T6
- **R36** The graticule at every unit, each fifth line heavier, over land and sea. It stops where text begins. `sheet.graticule` ← finlande/T3, finlande/T12
- **R37** The double rule, thick outside and thin inside, is for a plate, an inset and the water line of a section. `sheet.frame` ← finlande/T1, finlande/T12
- **R38** The error is a plate as large as the plate of the value, and the true error another. `sheet.errors` ← finlande/T6
- **R39** A key is a drawing of what it stands for: the stair goes down like the sea bed, and the ring is the plane of u itself. `sheet.stair`, `sheet.ring` ← finlande/T3, finlande/T5
- **R40** What happens in time is a pale trace on soot over a wave that is its clock. `sheet.trace` ← finlande/T13
- **R41** The bed of a section carries the phase as texture: red strokes where Re u > 0, dots where Re u < 0. `sheet.section` ← finlande/T8

## Surface and motion

- **R50** In three dimensions the solution is a block cut out of the sea. Its top is the map, in the flat inks of R22 to R34, and its cut sides are sections, in columns of tint. Poles rise as peaks, because trenches hide the poles behind the zeros; a switch turns them down. ← finlande/T8, finlande/T3
- **R51** The surface has no lamp, no gloss and no haze. Form is given by the lines of the steps and by one darker flat on the faces that are turned away. ← finlande/T3
- **R52** Lines keep their width on the screen. Tints and lines are fixed to the solution, so they hold still when the view turns. ← need: a pattern fixed to the screen swims
- **R53** In a film charts are placed in the order in which they were computed, one after another. Nothing fades, eases or slides. ← finlande/T13
- **R54** A page moves only when the reader moves it, apart from the slow turn of the block, which stops at the first touch and does not start for a reader who asks for less motion. ← need: the reader is in charge

- **R55** A surface with many sheets is drawn over the coordinate that makes it single-valued. The sides between sheets are ink lines of 3 px, which stand in for the graticule. On a disc heights and lines shrink with the tiles. Where no sheet was computed the page shows through, and only hairlines go on, until they are too dense to tell apart. `sea.surface` with `HOST` ← R50, need: a picture of an unbounded surface has to say where it ends
- **R56** Branches stacked over the plane of z: Re u is the height, Im u has the seven tints, with zero in the middle one, and the red line keeps its meaning. This is the one picture where a tint is not |u|, so its key says so. `sheet.sides` ← R22, R23
- **R57** The camera of a film stands, or it moves at a constant speed, a constant rate of zoom or a constant rate of turning from one barline of the score to the next. Over a lattice the rows set the speed: one row to a note. A cut falls on a barline. ← R53
- **R58** The ground of a film is soot, and soot is also what no chart has reached. Land and sea keep the inks of the day, so that the light comes with the charts. ← R26, R55
- **R59** Words in a film: Work Sans 650 at 92 px on a frame 1080 px wide, sentence case with a full stop, six at most, at the left on bare soot or on land and never on the sea. They stand at the top, under the first 200 px, or in the land under the field, and always clear of the right 120 px and the last 500 px, where the apps put their own. ← R1, R10, owner: "No more than 6 words"

## Voice

- **R60** A caption says what is encoded and the unit, in ten words at most, and ends with a full stop. Before: "This beautiful plot visualises the magnitude of the solution." After: "Depth is |u|. In section, 5 mm = 1." ← finlande/T14
- **R61** A sentence states what was computed and what it was checked against. Before: "Blazingly fast and highly accurate." After: "95,627 poles in 90 s; 124 of 124 against an independent reference." ← finlande/T14, subject: `PLAN.md` states targets so
- **R62** Words of equal rank stand in a row, in the same size. ← finlande/T11

## Refusals

1. No parchment, compass rose, cartouche, hachure or worn paper. ← finlande, "Against the cliché"; owner: "drop the pretend found card too skeuomorphic"
2. No smooth ramp of colour and no rainbow phase. ← R22, R33
3. No glow, gradient, shadow, gloss or rounded box. ← owner's record: no AI-lab look
4. No red for links, buttons or stress. ← R23
5. No box round the main map, and no single framed plate. ← R2, R3
6. No cards in a row, no big number over a small label, no small capitals over every heading. ← R7, R10
7. No figure that is not computed from an atlas. ← R30 to R41
8. No key made of a smooth bar. ← R39
9. No third weight of Work Sans in one title, and no title larger than the map's names. ← R10
10. No teal and brown in one plate. ← R24
11. No wall of text: on a page with a map the map is the largest thing. ← owner: "wall of text"
12. No tick marks for "passed". ← owner's record
