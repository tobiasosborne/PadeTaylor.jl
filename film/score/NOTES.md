# Le point

## The ten-second trial for the original cut

The Sound plugin offered AudioGen (`generate_audio`). It disclosed no model
version. Seed 95627, with three timed sections for the repeated D and trill,
the low D and the 24 inward semiquavers, yielded a 10 s stereo 48 kHz 16-bit
WAV and signed .dat state for extension. Both are in the local cache only.
I listened to the WAV. The acceleration and space around the bass came
through, but the low note enters around 4.1 s, over three frames late, and
the last figure breaks into irregular groups. The interface supplies mixed
audio, with no editable note events. The film uses the written score throughout.
No part of the trial enters the mix.

## Credits to carry with the film

Salamander Grand Piano V3 by Alexander Holm, [CC BY 3.0](https://creativecommons.org/licenses/by/3.0/).
[Original recordings](https://archive.org/details/SalamanderGrandPianoV3)
via the Ogg edition of @audio-samples/piano-velocity (1.0.5).
Edited for attack, pitch, dynamics, damping, spatial placement and reverberation.

[VS Chamber Orchestra 2 Community Edition](https://versilian-studios.com/vsco-community/),
Versilian Studios / Sam Gossner and Ivy Audio / Simon Dalzell, sample
cutting by Elan Hickler / Soundemote, [CC0](https://creativecommons.org/publicdomain/zero/1.0/).
[Source files](https://github.com/sgossner/VSCO-2-CE/tree/52ceb8232052f43e60090dbdccc6eff7d0252ac2).
The hall impulse is synthesized here.

## Playing the score

From the repository root, run `film/score/render`, then `film/score/check`.
Both enter the project's compute slice with `scripts/cap`. Render installs
a Python 3.12 environment with uv and fetches about 140 MiB of sample data
with curl on first use. Allow several minutes for downloads. The environment,
archives and samples live in `~/.cache/padetaylor-film/`. Only the named
Ogg audio members are read from the verified archives, into fresh folders.
The orchestral recordings are individual WAVs from a pinned revision.
No downloaded instrument code runs.

Edit `score.py` for the music, `mix.py` for the room and balance. Render writes
`score.mid` here and `film/build/score.wav` for the picture. The MIDI is
a performance map in concert pitch. Its General MIDI patches are suggestions.
The sampler chooses among eight velocity layers of the Yamaha C5. The
pianist can use a softer hammer colour for a line without losing its place
in the mix. The damper pedal varies continuously in the sampler. Partial
pedal lets the strings decay before the dampers come down. The grand sits
in front of harp, glockenspiel, timpani and strings. The room combines
early reflections and a diffuse
stereo tail. The treble decays in about 1.3 seconds and the bass in 2.9.

At 2 and 56 seconds the cut includes the hall, with a 3 ms de-click on
the outgoing side. At 60 the last note's residual room sound wraps under
the first hammer. There is no master fade.

## The writing

The cell is **D D E♭ A F♯ E**. Its repeated pitch gives the solver its tread,
the semitone leads into the trill, the tritone opens out and the two
descending intervals fold towards D. The meter is 3/4 at 90 quarter notes
per minute. Away from the picture attacks, the hands lean into a phrase
and give back the time before the barline. The flight stays strictly in time.

| Bars | Development |
| --- | --- |
| 1–2 | A low octave under the first D5. D5 and E♭5 crowd together at the solver times. All 281 steps are in the MIDI. The cue sheet rounds 198 to 2.0000 s. These have zero sounding time before the cut. Only D2 rings there. |
| 3 | Two hands close in from either side in 24 demisemiquavers. C♯ and E♭ frame the missing D5. |
| 4–5 | D5 arrives, the six tints build D major with a seventh and ninth and the red line adds a high D. The pedal lifts before the cut. |
| 6–7 | The middle D starts a new phrase, one attack per chart. A second statement begins a major sixth higher. |
| 8–11 | Eight statements in semiquavers over two in quarters. Open fifths and octaves accumulate against a slow descent on the harp. |
| 12–13 | The red plate climbs in octaves. Three bell strokes rise with it. A low A and the high D ring under the last bell for the still view. |
| 14–15 | Just the six notes, down an octave and twice as long, without pedal. |
| 16–18 | D5–A4–F♯5–E5 nine times in even semiquavers. Each of the 36 strokes marks a pole leaving the frame. Only the bass moves, D2–E2–F♯2 on the three barlines. The last bar swells by about 1.5 dB into the stair, as a listener who heard it blind against 6c0b4ea asked. |
| 19–21 | Dotted rhythm against the harp in three. D, F♯, B♭ and D again at the next cut. The bass falls by minor sixths. |
| 22–23 | A low D and timpani mark the change. Seven lines enter a quaver apart. A quiet bowed D and F♯ support the entries and lead into the strings of the relief. |
| 24–25 | One, three, nine, 27 and 81 attacks per beat. The last two generations split the nine pulses between hands and harp. |
| 26–28 | Against D the lower voice answers three pulses late in inversion on A♭. Four, five, then six pulses per beat. The registers pull apart and the bells enter for the last three beats. |
| 29–30 | D2 again, then the soft D5 that repeats when the film loops. |

## Entries before the disc

| Instrument | Entrances in seconds and purpose |
| --- | --- |
| Harp | 17.92, a descending pair of lines. From 20.09 the harp answers the piano between strokes, climbs with the red plate at 22 and reinforces the bell at 24.06. It returns after 36, 38 and 40 as the three beats against the dotted stair. At 42.006 it accents D with the fifth, then enters in the seven voices at 43 and 43⅔. |
| Glockenspiel | 22, 22⅔, 23⅓ and 24 trace the rising red and its crest. 36, 38 and 40 mark each turn a major third higher. The same sound crowns the relief. |
| Timpani | 22 and 24 mark the start and end of the red climb. A single returning stroke at 42 reinforces the bass on the change to seven branches. The drum returns under the last crescendo. |
| Cello, violin and viola | Cello and violin enter together at 42 on D and F♯, a quiet preparation for their paired lines at 50. Viola moves from A to G at 42⅔ and 43⅔. Over the G, violin takes A down to A♭ at 44 and 45, preparing the mirror key. |

The piano plays alone in the opening, empty land and flight. Its one
irregular trill follows the solver. Its single inward run traces the
Taylor rings. There are no separate sound effects or one-off patches.

## Listening and measurement

I listened to 20–50 seconds of the master through `audio()` in
`functions.exec`, using FFmpeg to decode three 10-second excerpts as
24 kHz mono WAV. This checks the downmix. I did not audition in stereo.

I rendered `6c0b4ea` in a temporary copy. From 46 to 60 seconds all 298
notes including touch, all 18 pedal changes and all 614 timed MIDI events
match. All 672,000 stereo PCM frames are identical with no gain correction.
The score restarts the seeded performance and sample offsets at the stair
so changes in the flight cannot alter later strikes. The two added bows
at 42 have their own room return that dies before 46. The master uses
the approved take's two limiter trims to preserve its peaks.

The check uses the WAV for timing, levels and format. It measures positive
spectral flux over ±80 ms, locating the abrupt level drop and subsequent
bass attack separately at the two hard cuts. At 60 it measures the first
attack on the loop. Section values use pyloudnorm and the complete file
uses FFmpeg's loudnorm input measurements. The MIDI count check also
compares the solver, ring, plate and first chart times to the cue sheet
and checks the 36 flight strokes and three bass notes.

```text
2880000 frames, 48000 Hz, 2 channels, PCM_24, 60.000 s
MIDI solver steps 281, disc generations [1, 3, 9, 27, 81]
cue (s)   attack (s)   error (ms)   section (s)     LUFS
  0.000        0.000           +0     0– 2         -18.33
  2.000        2.003           +3     2– 4         -26.08
  4.000        4.002           +2     4– 6         -20.12
  6.000        6.004           +4     6–10         -20.88
 10.000       10.001           +1    10–14         -21.81
 14.000       14.003           +3    14–22         -13.88
 22.000       22.003           +3    22–24         -11.16
 24.000       24.001           +1    24–26         -10.50
 26.000       26.004           +4    26–30         -38.10
 30.000       30.001           +1    30–36         -15.50
 36.000       36.002           +2    36–42         -16.15
 42.000       42.003           +3    42–46         -14.38
 46.000       46.003           +3    46–50         -15.40
 50.000       50.003           +3    50–56         -10.86
 56.000       56.003           +3    56–60         -29.46
 60.000       60.000           +0    loop to 0
Relief, LUFS per beat -14.5 -14.0 -12.3 -11.7 -11.1 -10.7 -9.5 -9.1 -8.4
Integrated -14.42 LUFS, true peak -1.24 dBTP, range 11.20 LU
```
