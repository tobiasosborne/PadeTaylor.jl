"""Le point, for piano and small orchestra. Concert pitches, C4 = 60.
Times are seconds from the first frame. One bar = 2 seconds = 3 beats.
Run this file to write the MIDI, or use ./render for both MIDI and audio.
"""
from dataclasses import dataclass
import json
from math import sin, pi
from pathlib import Path
from random import Random

import mido

HERE = Path(__file__).resolve().parent
CUE = json.loads((HERE.parent/"cues.json").read_text())
BEAT = CUE["beat"]
CELL = (0, 0, 1, 7, 4, 2)   # ré, ré, mi bémol, la, fa dièse, mi
PARTS = dict(piano=0, harp=46, violin=48, viola=41, cello=42, tremolo=44, glock=10, timpani=47)


@dataclass
class Note:
    part: str
    time: float
    key: int
    length: float
    velocity: int


notes, pedal = [], []
player = Random(95627)


def play(t, key, length, velocity, part="piano", *, free=False):
    # Small push into beat two, then give back the time before each downbeat.
    if free and t % 2:
        t += .014*sin(pi*t) + player.uniform(-.005, .005)
    v = round(velocity + player.uniform(-1.7, 1.7))
    notes.append(Note(part, t, key, length, min(127, max(1, v))))


def sustain(start, end):
    pedal.extend([(start, 110), (end, 0)])


# I. Seul. All 281 steps, including the coincident events at the cut.
steps = CUE["solver_steps"]
for i, t in enumerate(steps):
    dt = steps[i+1] - t if i+1 < len(steps) else 0
    key = 74 + (i >= 10 and i % 2)
    # The hammer has less and less distance to travel in the final 100 ms.
    speed = min(1, (dt/.027)**.31)
    play(t, key, min(.25, max(.0001, dt*.83), 4-t), (53 + 2.85*min(i, 20) + (7 if i%3 == 0 else -2))*speed)

for t in (4, 56):
    play(t, 38, 1.51 if t == 4 else 1.85, 57 if t == 4 else 49)

# II. The two edges of the circle approach D5. Take the upper line with
# the right hand and the lower with the left. Neither hand gets the D.
below = [-19,-15,-14,-12,-11,-8,-7,-5,-4,-3,-2,-1]
above = [19,16,14,13,10,9,7,6,4,3,2,1]
for beat in range(6):
    sustain(6+beat*BEAT+.018, 6+beat*BEAT+.53)
for i, t in enumerate(CUE["taylor_rings"]):
    edge = (below, above)[i%2]
    play(t, 74 + edge[i//2], .236 + .04*i/24, 41 + i*1.42 + (6 if i%4 == 0 else 0))

# D finally sounds. The disc, six washes of colour, the engraved line.
sustain(10, 13.87)
for t, key, v in zip(CUE["chart_plates"], [74,38,45,54,61,64,69,86], [84,64,59,53,52,55,61,72]):
    play(t, key, 13.72-t, v)


# III. Doucement marqué. Twelve charts, the answer borrowing the minor third.
theme = [74+x for x in CELL] + [78,78,79,85,81,79]
for i, t in enumerate(CUE["first_charts"]):
    play(t, theme[i], [.26,.33,.32,.40,.34,.30][i%6],
         [73,56,68,85,75,61,76,61,75,89,82,74][i])
for t in (14,16):
    sustain(t+.07, t+.88)
    sustain(t+1.01, t+1.83)

# IV. De plus en plus animé. Five bars, ten statements in the treble
# against two and a half in the bass. The bass sequence descends by whole tones.
bass = [38,38,39,45,42,40, 36,36,37,43,40,38, 34,34,35]
for i, k in enumerate(bass):
    t = 18+i*BEAT
    v = 62 + 2.3*i
    play(t, k, .48, v, free=True)
    if i >= 3:
        play(t, k+12, .59, v-22, "cello", free=True)
    if i >= 9:
        play(t+.009, k+12, .42, v-12)
    sustain(t+.027, t+.52)

for phrase, root in enumerate([74,69,71,76,72,67,73,78,80,82]):
    for j, offset in enumerate(CELL):
        i = 6*phrase+j
        t = 18 + i/6
        k = root+offset
        v = 59 + .68*i + [5,-6,0,9,-2,-5][j]
        play(t, k, .13, v, free=True)
        if phrase >= 3 and j in (0,3,4):
            play(t+.008, k-7, .14, v-14, free=True)
        if phrase >= 6 and j in (0,3):
            play(t+.013, k-12, .16, v-10, free=True)
        if phrase >= 8:
            play(t+1/12, k-16, .08, v-21, "harp", free=True)
# A single long-breathed descending counterline across the growing chords.
for i, key in enumerate([76,75,73,71,69,66]):
    play(22+i, key, 1.035, 49+i*6, "violin", free=True)
    play(22+i, key-9, .98, 41+i*6, "viola", free=True)

# The great bell and its two upper partials, then the empty coast.
sustain(28, 29.32)
for dt, k, v in [(0,33,102),(.009,45,93),(.018,64,88),(.024,71,92),(.029,78,99),(.034,86,109)]:
    play(28+dt, k, 1.28, v+9)
play(28, 45, 1.36, 102, "timpani")
for part, key, v in [("cello",45,91), ("viola",64,88), ("violin",78,92), ("tremolo",86,82)]:
    play(28, key, .76 + (key-45)*.008, v, part)
for i, key in enumerate([86,93,90]):
    play(28+i/3, key, 1.16-i*.21, 88-12*i, "glock")
for i, key in enumerate(CELL):
    play(30+i*BEAT, 62+key, [.41,.57,.65,.73,.60,.36][i],
         [30,23,26,34,26,20][i], free=True)

# V. Très vif. Theme in octaves, first on D then on C and B flat.
# The hands find different inversions as the ground rushes past.
for bar, (root, arch) in enumerate([
    (38, [0,7,14,16,21,26,25,21,16,14,7,4]),
    (36, [4,10,16,19,24,28,31,26,22,19,16,10]),
    (34, [7,14,19,23,26,31,35,31,28,26,23,19]),
]):
    start = 34+bar*2
    play(start, root, .72, 75+bar*4, "timpani")
    for j, x in enumerate(CELL):
        t = start+j/3
        v = [93,75,83,98,86,79][j]+bar*2
        play(t, root+x, .23, v, free=True)
        play(t+.008, root+x+12, .23, v-11, free=True)
        if j in (0,3):
            play(t, root+x+12, .82, v-24, "cello")
            sustain(t+.02,t+.48)
    for j, x in enumerate(arch):
        play(start+j/6, root+24+x, .162, 74+bar*4+7*sin(j*pi/12), free=True)
        if j%3 != 2:
            play(start+j/6+1/12, root+17+x, .18, 54+bar*3+j, "harp", free=True)

# VI. Escalier. A major third per revolution. The bass descends a minor
# sixth between turns. The new treble at 46 completes the octave on D.
for turn, start in enumerate(CUE["turns"][:-1]):
    root = 62+turn*4
    for j, x in enumerate(CELL):
        t = start+j/3
        play(t, root+x, .29, [82,67,75,90,81,70][j]+turn*4, free=True)
        play(t+1/6, root+12+CELL[5-j], .16, 57+4*turn+2*j, "harp", free=True)
    low = 50-8*turn
    play(start, low, 1.24, 73+turn*5)
    play(start, low+7, 1.24, 62+turn*5, "cello")
    play(start+1, root-3, .81, 64+5*turn, "viola")
    play(start+4/3, root+16, .55, 64+turn*6, "violin")
    sustain(start+.03, start+1.58)

# Seven entries one quaver apart. Each line finishes on a different pitch,
# held across the others to make an open dominant with a sharpened fourth.
voices = [
    ("piano",  [74,74,75,81,78,76]),
    ("cello",  [38,38,39,45,42,38]),
    ("viola",  [57,57,56,50,53,55]),
    ("harp",   [66,66,67,73,70,69]),
    ("violin", [78,78,77,71,74,78]),
    ("piano",  [50,50,51,57,54,48]),
    ("tremolo",[81,81,82,88,85,80]),
]
for i, (start, (part, line)) in enumerate(zip(CUE["branches"], voices)):
    for j, key in enumerate(line):
        t = start+j/3
        play(t, key, (49.79-t if j == 5 else .323),
             83 + 4*sin(pi*j/5) + i*.8 - 7*(j==1), part)

# VII. Le disque. Nonuplets. One, three, nine, 27 and 81 attacks.
# D major against the reflected cell on Ab, a three-pulse delay. The
# companions are distributed among the desks, not 81 hammers on one key.
for generation, start in enumerate(CUE["generations"]):
    n = min(9, 3**generation)
    for j in range(n):
        t = start+j*BEAT/n
        index = [0,1,4,13,22][generation]+j
        up = 74+CELL[index%6]
        down = 56-CELL[(index-3)%6]
        v = 89+generation*2+[5,-5,0][j%3]
        play(t, up, .85*BEAT/n, v)
        if generation >= 3:
            play(t+.004, down, .095, v-5)
            play(t+.009, up-7, .16, v-22, "harp")
        if generation == 4:
            for part, key, dv in [("piano",up+12,-12), ("piano",down-12,-12),
                                  ("harp",down+12,-27), ("violin",up,-30),
                                  ("viola",down+12,-31), ("cello",down,-27)]:
                play(t+player.uniform(.001,.016), key, .115, v+dv, part)

# Tiles pour past. The two hands continue in contrary motion, changing
# register by contrary thirds. The long string lines take over the accents.
for i in range(24):
    t = 50+(5+i/6)*BEAT
    turn, j = divmod(i,6)
    up = [74,78,82,86][turn]+CELL[j]
    down = [56,52,48,44][turn]-CELL[(j-3)%6]
    v = 99+.79*i+[5,-4,1,6,0,-2][j]
    play(t, up, .10, v, free=i!=0)
    play(t+.005, down, .10, v-4, free=i!=0)
    play(t+.011, up-7, .14, v-10, free=i!=0)
    if i%3 == 0:
        play(t, down-12, .26, v-5)
        play(t+.015, up+12, .24, v-36, "glock")
    if i < 23:
        play(t+1/18, up-12, .16, v-24, "harp", free=True)
for i in range(4):
    t = 50+(5+i)*BEAT
    sustain(t+.02,t+.45)
    for part, key in [("cello", 44-i*2), ("viola", 56+i*2),
                      ("violin", 74+i*2), ("tremolo", 81+i*2)]:
        play(t, key, .68, 81+10*i, part)
    if i in (0,2,3):
        play(t, 44-i*2, .75, 96+i*7, "timpani")

# The bass of bar 3 was put in above. Last and first notes share a key.
play(58, 74, .84, 36)


def midi():
    # 0.1 ms spacing of solver steps, plus a little headroom for equal ticks.
    out = mido.MidiFile(ticks_per_beat=12000)
    conductor = out.add_track("Le point")
    conductor.append(mido.MetaMessage("time_signature", numerator=3, denominator=4))
    conductor.append(mido.MetaMessage("set_tempo", tempo=mido.bpm2tempo(90)))
    tick = lambda t: round(t*out.ticks_per_beat/BEAT)
    conductor.append(mido.MetaMessage("end_of_track", time=tick(60)))
    for channel, (part, program) in enumerate(PARTS.items()):
        track = out.add_track(part)
        track.append(mido.Message("program_change", channel=channel, program=program))
        events = []
        if part == "piano":
            for t, value in pedal:
                events.append((tick(t), mido.Message("control_change", control=64, value=value)))
        # Releasing an overlapping note after its next attack can silence
        # the new strike on MIDI players. Release before rearticulation.
        following = {}
        for note in sorted(notes, key=lambda n: -n.time):
            if note.part != part:
                continue
            start = tick(note.time)
            end = tick(note.time+note.length)
            end = max(start+1, min(end, following.get(note.key, end)))
            following[note.key] = start
            events.append((start, mido.Message("note_on", note=note.key, velocity=note.velocity)))
            events.append((end, mido.Message("note_off", note=note.key, velocity=0)))
        last = 0
        for when, msg in sorted(events, key=lambda x: (x[0], x[1].type=="note_on")):
            track.append(msg.copy(time=when-last, channel=channel))
            last = when
    out.save(HERE/"score.mid")


if __name__ == "__main__":
    midi()
