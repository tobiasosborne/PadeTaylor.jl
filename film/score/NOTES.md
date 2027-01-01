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
a Python 3.12 environment with uv and fetches about 68 MiB of sample data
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
in front of harp, glockenspiel and timpani. The room combines early reflections and a diffuse
stereo tail. The treble decays in about 1.3 seconds and the bass in 2.9.

At 2 and 56 seconds the cut includes the hall, with a 3 ms de-click on
the outgoing side. At 60 the last note's residual room sound wraps under
the first hammer. There is no master fade.

## The writing

The cell is **D D E♭ A F♯ E**. Its repeated pitch gives the solver its tread,
the semitone leads into the trill, the tritone opens out and the two
descending intervals fold towards D. The meter is 3/4 at 90 quarter notes
per minute. Away from the picture attacks, the hands lean into a phrase
and give back the time before the barline. In the flight and the disc,
the first finger takes a little more time, thumb crossings are lighter,
and the hands meet on the next beat. They lift early before the stair.

| Bars | Development |
| --- | --- |
| 1–2 | A low octave under the first D5. D5 and E♭5 crowd together at the solver times. All 281 steps are in the MIDI. The cue sheet rounds 198 to 2.0000 s. These have zero sounding time before the cut. Only D2 rings there. |
| 3 | Two hands close in from either side in 24 demisemiquavers. C♯ and E♭ frame the missing D5. |
| 4–5 | D5 arrives, the six tints build D major with a seventh and ninth and the red line adds a high D. The pedal lifts before the cut. |
| 6–7 | The middle D starts a new phrase, one attack per chart. A second statement begins a major sixth higher. |
| 8–11 | Eight statements in semiquavers over two in quarters. Open fifths and octaves accumulate against a slow descent on the harp. |
| 12–13 | The red plate climbs in octaves. Three bell strokes rise with it. A low A and the high D ring under the last bell for the still view. |
| 14–15 | Just the six notes, down an octave and twice as long, without pedal. |
| 16–18 | The bass takes the cell. Above it the right hand rises in D, descends in chromatic thirds over F, then crosses the harp in octatonic runs over B♭. |
| 19–21 | Dotted rhythm against the harp in three. D, F♯, B♭ and D again at the next cut. The bass falls by minor sixths. |
| 22–23 | A low D and timpani mark the change. Seven lines enter a quaver apart. Piano and harp exchange the long notes under moving lines. |
| 24–25 | One, three, nine, 27 and 81 attacks per beat. The last two generations split the nine pulses between hands and harp. |
| 26–28 | Against D the lower voice answers three pulses late in inversion on A♭. Four, five, then six pulses per beat. The registers pull apart and the bells enter for the last three beats. |
| 29–30 | D2 again, a soft D5 and an unresolved C♯5. The first D5 of the loop answers it. |

## Listening and measurement

I used FFmpeg under `scripts/cap` to decode consecutive excerpts of
`film/build/score.wav` as 24 kHz mono PCM WAV and returned the audio through
the `audio()` input of `functions.exec`. I could hear those clips. This
checks the mono downmix, without speaker playback or a stereo audition.

In the first recut pass the rise levelled off too soon. The last three
beats measured −8.7, −8.7 and −8.6 LUFS. I rewrote the canon to accelerate
from four to six pulses per beat, saved the strongest octave doublings
for the last bar and eased the bells at the earlier crest. I also moved
the branch accent from glockenspiel to harp over the bass. After listening
to the recut, I reassigned all bowed parts to piano and harp. I auditioned
the new accents at 10 and 36 seconds, the bells, branches and fast runs,
then the C♯ across the loop.

The check uses the WAV for timing, levels and format. It measures positive
spectral flux over ±80 ms, locating the abrupt level drop and subsequent
bass attack separately at the two hard cuts. At 60 it measures the first
attack on the loop. Section values use pyloudnorm and the complete file
uses FFmpeg's loudnorm input measurements. The MIDI count check also
compares the solver, ring, plate and first chart times to the cue sheet.

```text
2880000 frames, 48000 Hz, 2 channels, PCM_24, 60.000 s
MIDI solver steps 281, disc generations [1, 3, 9, 27, 81]
cue (s)   attack (s)   error (ms)   section (s)     LUFS
  0.000        0.000           +0     0– 2         -18.40
  2.000        2.003           +3     2– 4         -26.15
  4.000        4.002           +2     4– 6         -20.19
  6.000        6.004           +4     6–10         -20.95
 10.000       10.001           +1    10–14         -21.88
 14.000       14.003           +3    14–22         -13.95
 22.000       22.003           +3    22–24         -11.22
 24.000       24.001           +1    24–26         -10.57
 26.000       26.004           +4    26–30         -38.17
 30.000       30.000           +0    30–36         -12.83
 36.000       36.001           +1    36–42         -15.06
 42.000       42.001           +1    42–46         -14.29
 46.000       46.002           +2    46–50         -15.63
 50.000       50.003           +3    50–56         -10.98
 56.000       56.004           +4    56–60         -30.18
 60.000       60.000           +0    loop to 0
Relief, LUFS per beat -14.6 -14.1 -12.4 -11.8 -11.5 -10.7 -9.7 -8.7 -8.3
Integrated -14.05 LUFS, true peak -1.28 dBTP, range 11.40 LU
```
