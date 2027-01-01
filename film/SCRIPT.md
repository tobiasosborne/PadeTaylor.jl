# The film, one minute

Vertical, 1080 × 1920, 30 frames a second, 60 s. Night scheme (R26). The idea in one line: **a line dies at one pole; the same
point becomes a place, then a map, then a world with more than one answer, and the world shuts again into the one point.**

The music is in 3/4 at ♩ = 90. A bar is 2 s, a beat ⅔ s, a quaver ⅓ s, a semiquaver ⅙ s. There are 30 bars, and every cut falls on a
barline. Words stand low on the left, clear of the buttons of the apps, three at most.

| Time | Bar | Seen | Computed from | Words | Sound |
|---|---|---|---|---|---|
| 0–4 | 1–2 | One pale line runs along the real axis. Each step of the solver is a dot. The steps shrink, crowd, and the line leaves the frame upwards. | a Dormand–Prince 5(4) integrator with step control on u″ = 6u² − z, which really dies there after 281 steps | – | one note for each step, at the time of the step: an accelerando made by the integrator, from single notes into a trill |
| 4–6 | 3 | The line has stopped. One red point, where it died. | the pole at −2.384168769569 | One pole. | cut dead; one low note rings |
| 6–10 | 4–5 | The same point, from above. Taylor polynomials of higher and higher order: the curve that bounds where each is right. They crowd against a circle, and the point is on it. | the jet of the solution at 0, orders 3 to 72 by threes | – | one semiquaver for each curve, closing in on a note that it never reaches |
| 10–14 | 6–7 | The same numbers, as a quotient of two polynomials. A disc is laid **over** the point. Its seven tints are printed one after the other, then the red lines, which meet at the pole. First colour in the film. | one chart of the package, from the same jet | One chart. | the note is reached: the first chord, in layers, one for each plate |
| 14–18 | 8–9 | Cut: upright, −Re z is up. Twelve discs, one each quaver, climb from far out in the calm down to the origin. | the first twelve charts of the atlas on 600 × 600, in the order in which they were computed | – | the theme, one note for each chart |
| 18–28 | 10–14 | The flood. 12 charts become 669,432, in the order of computing, at a constant rate of growth, and the camera goes back at a constant rate. Poles in rows, then in thousands. | the same atlas | An atlas. (18–24) | a toccata: the theme in diminution, over itself in augmentation; planed chords; one long crescendo |
| 28–30 | 15 | The whole wedge stands still. | the same: every pole in the box | 95,627 poles. | the top of the first wave; bells |
| 30–34 | 16–17 | The other side of the coast: flat land. Nothing. | the same atlas in its sector without poles | Here, none. | almost silence: the theme once, bare, in slow notes |
| 34–40 | 18–20 | In relief. Low and fast over the field, every pole a peak, to the horizon. | the same atlas | – | attack; the theme in the bass under running figures |
| 40–46 | 21–23 | Painlevé III about its branch point. The surface is unrolled as a stair, one turn a bar, and after a turn it does not close. | `piii_turns`: a general solution over three turns | Go round once. (40–42) Another answer. (42–46) | the theme comes round a major third higher each turn: after three it is at the octave, and it is not the same place |
| 46–50 | 24–25 | Seven branches of one solution, laid through each other one each quaver, turning. | `pvi_klein`: Klein's algebraic solution of Painlevé VI | – | one voice for each branch, until seven sound together |
| 50–56 | 26–28 | The disc. One tile, then its neighbours, then theirs, one generation a beat. Then the whole tessellation streams past: every tile is a sheet of one solution. | `pvi_sheets`: a general solution of Painlevé VI on 177 sheets | 177 sheets. (53⅓–56) | each generation three times as many notes; the theme against its mirror image, in two keys; the loudest place |
| 56–60 | 29–30 | Cut. The one red point on the axis, as at the start. | | PadeTaylor.jl | the low note of bar 3, and the first note of the film. The last frame is the first: it loops |

Exact times are in `cues.json`, which `film/cues.py` writes from the data.

**Rules for the camera** (R57 of the design package): it stands, or it moves at a constant speed, a constant rate of zoom or a
constant rate of turning, from one cut to the next. Nothing fades or eases.

**Wordiest moment:** three words.
