# Le point

## The ten-second trial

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
The WAV uses eight velocity layers of the Yamaha C5, damper pedal, pitch-dependent
key damping, bowed and tremolo strings, harp, glockenspiel and timpani.
The sampled attacks are aligned before transposition. The hall combines
early reflections and a diffuse stereo tail with longer bass decay. At 4
and 56 seconds the cut includes the hall, with a 3 ms de-click on the
outgoing side. At 60 the last note's residual room sound wraps under the
first hammer. There is no master fade. The last cached run took 17 seconds.
Two successive renders produced byte-identical WAV and MIDI files.

## The writing

The cell is **D D E♭ A F♯ E**. The first repeated pitch gives the solver
its tread. The semitone tips it into the trill. The tritone opens out and
the two descending intervals fold back towards D. The meter is 3/4 at
90 quarter notes per minute. Between picture cues a small variation of
tempo within the bar is written into the attacks.

| Bars | Development |
| --- | --- |
| 1–3 | D5, then D5/E♭5 at the solver times. All 281 steps are in the MIDI. The cue sheet rounds 192 of them to 4.0000 s. These have zero sounding time before the cut. Only the low D2 rings there. |
| 4–7 | Two hands close on D5 from either side. C♯ and E♭ leave it missing until the disc appears. The six tints build D major with a seventh and ninth. The red line adds a high D. |
| 8–9 | One attack per chart. A second statement starts a major third higher, inflecting its last two notes down a semitone. |
| 10–15 | The cell in semiquavers over the same contour in quarters, with the bass sequence descending by whole tones. Open fifths and octaves accumulate against descending strings. A low A, D above it and ringing upper notes make the bell. |
| 16–17 | Just the six notes, down an octave and twice as long, without pedal. |
| 18–20 | The cell in bass octaves on D, C and B♭. The right hand opens wider over each pass, with harp between its attacks. |
| 21–23 | D, F♯, B♭, then D an octave higher at the next cut. The bass falls by minor sixths while the harp reverses the order of the cell. |
| 24–25 | Seven entries a quaver apart, direct and inverted. The lines hold different endings together over D. |
| 26–28 | One, three, nine, 27 and 81 attacks per beat. The last two generations split the nine pulses between players. The lower voice answers three pulses late in inversion on A♭ against D. The hands pull apart in major thirds until the cut. |
| 29–30 | D2 again and the first D5, now very soft, leading into its repetition on the loop. |

## Listening and measurement

I auditioned the whole score in consecutive excerpts, revisited the hard
cuts and listened across the loop in a mono downmix. In the first pass
the notes circling D were too detached, the cellos obscured the piano in
the flood and the glockenspiel drew attention away from the last canon.
I added short pedal changes and longer finger holds, let the trill build
longer, reduced the cellos and last bells and staggered the string releases
at the first crest. The final attack now leaves space for the low D.
The exposed string entrances in the turns are where I hear the samples
most clearly. I have not auditioned the stereo image on speakers.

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
  0.000        0.001           +1     0– 4         -20.57
  4.000        4.004           +4     4– 6         -26.09
  6.000        6.001           +1     6–10         -22.23
 10.000       10.003           +3    10–14         -21.50
 14.000       14.002           +2    14–18         -22.21
 18.000       18.002           +2    18–28         -13.87
 28.000       28.002           +2    28–30         -11.92
 30.000       30.002           +2    30–34         -37.84
 34.000       34.000           +0    34–40         -11.43
 40.000       40.002           +2    40–46         -17.00
 46.000       46.004           +4    46–50         -14.84
 50.000       50.004           +4    50–56          -9.90
 56.000       56.003           +3    56–60         -29.69
 60.000       60.001           +1    loop to 0
Integrated -14.06 LUFS, true peak -1.28 dBTP, range 12.70 LU
```
