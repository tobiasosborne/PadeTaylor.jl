# The film, one minute

Vertical, 1080 × 1920, 30 frames a second, 60 s. Night scheme (R26). The idea in one line: **a line dies at one pole; the same
point becomes a place, then a map, then a world with more than one answer, and the world shuts again into the one point.**

The music is in 3/4 at ♩ = 90. A bar is 2 s, a beat ⅔ s, a quaver ⅓ s, a semiquaver ⅙ s. There are 30 bars, and every cut falls on a
barline. Words stand at the top left, or in the land under the field, clear of the buttons of the apps.

| Time | Bar | Seen | Computed from | Words | Sound |
|---|---|---|---|---|---|
| 0–2 | 1 | A red point. One pale line runs towards it along the real axis. Each step of the solver is a dot. The steps shrink, crowd, and the line leaves the frame upwards. | a Dormand–Prince 5(4) integrator with step control on u″ = 6u² − z, which really dies there after 281 steps | – | one note for each step, at the time of the step: an accelerando made by the integrator, from single notes into a trill |
| 2–4 | 2 | The line has stopped. | the pole at −2.384168769569 | One pole. | cut dead; one low note rings |
| 4–6 | 3 | The same point, from above. Taylor polynomials of higher and higher order: the curve that bounds where each is right. They crowd against a circle, and the point is on it. | the jet of the solution at 0, orders 3 to 72 by threes | – | one note for each curve, closing in on a note that is not reached |
| 6–10 | 4–5 | The same numbers, as a quotient of two polynomials. A disc is laid **over** the point. Its seven tints are printed one after the other, then the red lines, which meet at the pole. First colour in the film. | one chart of the package, from the same jet | One chart. | the note is reached: the first chord, in layers, one for each plate |
| 10–14 | 6–7 | Cut: upright, −Re z is up. Twelve discs, one each quaver, climb from far out in the calm down to the origin. The light comes with them. | the first twelve charts of the atlas on 600 × 600, in the order in which they were computed | – | a fresh start on the barline; the theme, one note for each chart |
| 14–22 | 8–11 | The flood. 12 charts become 669,432, in the order of computing, at a constant rate of growth, and the camera goes back at a constant rate. | the same atlas | An atlas. (14–18) | a toccata: the theme in diminution, over itself in augmentation; planed chords; one long crescendo, which gains with the field |
| 22–26 | 12–13 | The last plate, in red: every pole, in the order of the atlas. It climbs through the field for 2 s, and then the whole stands. | the same: every pole in the box | 95,627 poles. | the top of the first wave; the red climbs 22–24; bells, 24–26 let it ring |
| 26–30 | 14–15 | The camera goes down from the red field into the land beside it. Nothing. | the same atlas in its sector without poles | Here, none. (26⅔–30) | almost silence: the theme once, bare, in slow notes |
| 30–36 | 16–18 | In relief. Low and fast over the field, turning, every pole a red peak, to the horizon. The lattice sets the speed: one pole of the real axis leaves the frame on every semiquaver, six a second. | the same atlas | – | attack; one figure in even semiquavers, repeated, over a plain bass: a row of poles to a note |
| 36–42 | 19–21 | Painlevé III about its branch point. The surface is unrolled as a stair, one turn a bar, and after a turn it does not close. | `piii_turns`: a general solution over three turns | Go round once. (36–38) Another answer. (38–42) | a new gear on the barline; the theme comes round a major third higher each turn: after three it is at the octave, and it is not the same place |
| 42–46 | 22–23 | Seven branches of one solution, laid through each other one each quaver, turning. | `pvi_klein`: Klein's algebraic solution of Painlevé VI | Seven at once. (44–46) | an accent on the barline; one voice for each branch, until at 44 seven sound together |
| 46–50 | 24–25 | The disc. One tile, then its neighbours, then theirs, one generation a beat; from 48⅔ the whole tessellation streams past. Every tile is a sheet of one solution. | `pvi_sheets`: a general solution of Painlevé VI on 177 sheets | 177 sheets. (48⅔–52) | each generation three times as many notes |
| 50–56 | 26–28 | The same disc rises in relief, streams about its cusps, and comes nearer until it fills the frame. | the same | | the climax, three bars long and growing to its last beat: the theme against its mirror image, in two keys |
| 56–60 | 29–30 | Cut. The one red point, as at the start. | | PadeTaylor.jl | the low note of bar 2, and the first note of the film. The last frame is the first: it loops |

Exact times are in `cues.json`, which `film/cues.py` writes from the data.

**Rules for the camera** (R57 of the design package): it stands, or it moves at a constant speed, a constant rate of zoom or a
constant rate of turning, from one cut to the next. Nothing fades or eases.

**Wordiest moment:** three words, “Go round once.” and “Seven at once.”
