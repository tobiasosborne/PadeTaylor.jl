# Lithographe: rules

**The idea.** The plane is printed from five stones. Each stone answers one question about the value u = P/Q and prints where the answer is yes; the overprint of them is the function, and any stone can be taken away to see what it said.

Five ideas, each from another trait:
1. (T13, T12) One stone, one question about u; the sum is the function. **Chosen**: only this lead has a picture that is a sum of separately drawn, separately meaningless layers, and a complex value needs several readings on one place. Three half turns of arg u overprint to six hues, which closes the circle by itself.
2. (T8) Charts as plates laid over each other in the order of growth. Kept inside 1, for the film and pieces 6, 12, 14.
3. (T1, T2) The plane cut into unequal samples, each from other stones. Kept inside 1, as the form of the page.
4. (T4) P from one stone and Q from another; at a pole the stone Q is bare. Struck: exact and neat, but it shows no phase.
5. (T7) The chart's error as the coarseness of its grain. Struck as the main idea: it would do for any stipple engraver. Kept for pieces 15, 16.

Three print pages were sketched (`sketch.html?a`, `?b`, `?c`): samples in register, one bleeding field, a proof strip beside the sum. The first was developed. The other two are posters or pages with a picture; the first could only come from these plates.

## Rules
- **R1** The sheet is a flat blue-green ink, and paper is only what the stones leave bare. ← lithographe/T3, colour from lithographe-03 and lithographe-08, lightened by me
- **R2** One stone, one question. Yellow, rose and blue: is arg u within 90° of 300°, 60°, 180°? Gold: does another chart take over here? Dark: does |u| pass a power of two, or exceed 32? ← lithographe/T13
- **R3** Three phase inks, never a wheel of hues: the other three colours come from overprint, multiplied on the paper. Nothing is transparent in any other way. ← lithographe/T12, lithographe/T3
- **R4** A flat area carries a second tone of its own ink: every other octave of |u|, and checks of 7.5° where u is slow. Two inks may change places as figure and ground. ← lithographe/T4
- **R5** Tone is grain of one ink at full strength, never a tint or a gradient. It thins to bare paper at a zero. ← lithographe/T7
- **R6** The dark is a brown-violet, comes last and closes the forms. Its line grows heavier towards the pole. ← lithographe/T6
- **R7** Gold is flat ochre without shine and is used only for the edges of charts. It covers, it does not mix. ← lithographe/T5
- **R8** A pole is a bull's-eye: dark core |u| > 32, paper ring, then rings at 16, 8, 4, 2, 1. Charts as discs hide each other in the order of growth, with a stippled edge. ← lithographe/T8
- **R9** Titles are hairline capitals with forked ends, spaced, outside the picture: one in the middle, two smaller at the sides. No word lies on a picture. ← lithographe/T9
- **R10** Running text is a 19th-century French roman; nothing below 6.6 pt in print, 15 px on screen, 30 px in film. ← need: legible, and lithographe/T10 for the letterform
- **R11** Pieces are unequal, rectangular, flush, with one gutter of 3 mm, and cut from one sheet in register. One piece takes a third of the block. ← lithographe/T1, lithographe/T2
- **R12** Edges cut poles and discs; nothing is scaled to fit its piece. Crosses mark the axes of z and nothing else. ← lithographe/T2, lithographe/T14
- **R13** Every figure has the bar of its inks in printing order, neighbours run over each other at a slant, and each has its question beside it. ← lithographe/T12
- **R14** One line under the picture: left how it was read, centre the equation, right the scale. ← lithographe/T10
- **R15** Numbers stand in the gutter or margin; the captions are together in one place. ← lithographe/T11
- **R16** Unfinished states are shown: one, two, three and all stones side by side. On screen the cross cuts the sheet into them. ← lithographe/T13
- **R17** No motif from the plates, no aged paper, no faked slip of register. ← need: the brief's danger; lithographe/T14 is used only for the crosses
- **R18** The sheet, the key and the bar are all computed by `stones.js` from the atlas; a zero and a pole get no special drawing. ← need: figures computed from the data

## Type
"Fourche" is drawn for this candidate from centre lines by `fonts/fourche.py`, after the titles in lithographe-02, 10 and 12: capitals, figures and É only, three weights, no kerning. Lowercase keys give capitals, so never set mathematics in it. Old Standard TT (OFL, licence in `fonts/`).
