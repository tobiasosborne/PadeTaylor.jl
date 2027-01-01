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
PARTS = dict(piano=0, harp=46, glock=10, timpani=47)


@dataclass
class Note:
    part: str
    time: float
    key: int
    length: float
    velocity: int
    touch: float   # Hammer colour, independent of balance in the chord


notes, pedal = [], []
player = Random(95627)


def play(t, key, length, velocity, part="piano", *, free=False, touch=0):
    # Let the piano lean into a phrase and give back time at the cadence.
    # All picture attacks stay on their frame. Spread chords separately.
    if free and t % 2:
        u = t % 2 / 2
        depth = .035 if 26 <= t < 30 or 36 <= t < 42 else .019
        t += depth*sin(2*pi*u) - .009*sin(pi*u) + player.uniform(-.005, .005)
    v = round(velocity + player.uniform(-2.2, 2.2))
    notes.append(Note(part, t, key, length, min(127, max(1, v)), touch))


def sustain(start, end, depth=112):
    pedal.extend([(start, depth), (end, 0)])


def roll(t, keys, length, v, spread=.030):
    """From the bass up to the singing voice. Leave room inside the chord."""
    for i, key in enumerate(keys):
        weight = -3 if i == 0 else 0 if i == len(keys)-1 else -23
        dt = spread*i/(len(keys)-1)
        play(t+dt, key, length-dt, v+weight, touch=-7 if weight < -5 else 0)


# The hand spends a little longer on the first finger and slips over
# the thumb. All the players share the same pulse. The next beat is fixed.
def gesture(start, j, count):
    beat, finger = divmod(j, count)
    t = start + beat*BEAT
    last = round(t/BEAT) % 3 == 2 and t < 55
    u = finger/count
    drift = (.013 + .005*sin(4*t))*sin(2*pi*u)
    if finger:
        drift += player.uniform(-.004,.004)
        if last:
            drift -= .032*u*u
    weight = {
        2: (4,-5),
        3: (9,-9,-3),
        4: (9,-6,2,-10),
        5: (9,-6,-2,4,-10),
        6: (9,-5,-9,5,-3,-7),
        9: (7,-6,-3,4,-8,0,6,-3,-7),
    }[count][finger]
    lift = last and finger == count-1
    return t + u*BEAT + drift, weight-(5 if lift else 0), .54 if lift else 1


# I. Seul. The initial D, doubled down into the body of the piano.
steps = CUE["solver_steps"]
play(0, 38, .57, 82)
play(.009, 50, .40, 60, touch=-12)
sustain(.021,.53,69)
for i, t in enumerate(steps):
    dt = steps[i+1] - t if i+1 < len(steps) else 0
    key = 74 + (i >= 8 and i % 2)
    # The hammer travels less and less far as the steps coalesce.
    speed = min(1, (dt/.019)**.24)
    accent = [106,51,75,66,85,74,79,86]
    v = accent[i] if i < 8 else 73+2.4*min(i,17)+(6 if i%3 == 0 else -3)
    play(t, key, min(.20, max(.0001, dt*.91), 2-t), v*speed, touch=-6)

for t in (2,56):
    play(t, 38, 1.36 if t == 2 else 1.68, 58 if t == 2 else 51, touch=-10)

# II. The two edges of the circle approach D5. Neither hand gets the D.
below = [-19,-15,-14,-12,-11,-8,-7,-5,-4,-3,-2,-1]
above = [19,16,14,13,10,9,7,6,4,3,2,1]
for beat in range(3):
    sustain(4+beat*BEAT+.018, 4+beat*BEAT+.52, 61)
for i, t in enumerate(CUE["taylor_rings"]):
    edge = (below, above)[i%2]
    play(t, 74 + edge[i//2], .119 + .024*i/24, 48+i*1.35+(7 if i%4==0 else 0), touch=-12)

# D finally sounds. The disc, six washes of colour, the engraved line.
# Lift both hands early enough for the start of the next phrase to speak.
sustain(6,9.01)
for t, key, v in zip(CUE["chart_plates"], [74,38,45,54,61,64,69,86], [91,71,55,49,47,53,58,77]):
    play(t, key, 8.92-t, v, touch=-9)

# III. Doucement marqué. Start in the middle register after that high D.
# Twelve charts. The second answer climbs a sixth, with a minor inflection.
theme = [62+x for x in CELL] + [71,71,72,78,74,72]
for i, t in enumerate(CUE["first_charts"]):
    play(t, theme[i], [.24,.35,.31,.48,.35,.29][i%6],
         [104,58,74,87,72,61,81,65,74,92,80,68][i], touch=-5 if i%6==0 else -11)
for t in (10,12):
    sustain(t+.035, t+.81, 70)
    sustain(t+.99, t+1.79, 91)

# IV. De plus en plus animé. Four bars, eight statements in the treble
# over two in the bass. The bass sequence descends by a whole tone.
for i, k in enumerate([38+x for x in CELL]+[36+x for x in CELL]):
    t = CUE["flood"]["from"] + i*BEAT
    v = 68 + 2.9*i
    play(t, k, .51, v, free=True, touch=-7)
    if i >= 4:
        play(t+.015, k+12, .43, v-19, free=True, touch=-12)
    sustain(t+.032, t+.57, 78 if i%3 else 92)

for phrase, root in enumerate([74,69,71,76,72,73,78,80]):
    for j, offset in enumerate(CELL):
        i = 6*phrase+j
        t = 14 + i/6
        k = root+offset
        v = 64 + .86*i + [6,-8,0,9,-2,-7][j]
        play(t, k, .153, v, free=True, touch=-10+phrase)
        if phrase >= 2 and j in (0,3,4):
            play(t+.009, k-7, .14, v-22, free=True, touch=-13)
        if phrase >= 5 and j in (0,3):
            play(t+.017, k-12, .16, v-17, free=True, touch=-8)
        if phrase >= 6:
            play(t+1/12, k-16, .15, v-25, "harp", free=True)
# A slow harp descent behind the piano.
for i, key in enumerate([73,71,69]):
    play(17.92+i*1.38, key, 1.28, 54+i*6, "harp")
    play(17.98+i*1.38, key-9, 1.11, 48+i*6, "harp")

# The red plate climbs for a bar. Take the line from the bass to the bells.
for i, key in enumerate([34,41,48,50,54,57,61,64,66,69,74,78]):
    t = 22+i/6
    play(t, key, .50, 87+i*1.68, free=True)
    play(t+.014, key+12, .39, 67+i*2, free=True)
    if i%2 == 0:
        play(t+.038, key+7, .45, 76+i, "harp")
play(22, 34, 1.29, 89, "timpani")
play(22.026, 46, 1.49, 73, "harp")
play(22.69, 69, 1.24, 67, "harp")
for beat, key in enumerate([79,86,90]):
    play(22+beat*BEAT, key, 1.12, 67+beat*5, "glock")
sustain(22.02,22.94,79)
sustain(23.01,23.93,94)
sustain(24,25.24)
roll(24, [33,45,64,71,78,86], 1.14, 110, .041)
play(24, 45, 1.28, 93, "timpani")
play(24, 93, 1.22, 79, "glock")
play(24.064, 78, 1.09, 69, "harp")

# Bare ground. No pedal, one sound at a time.
for i, key in enumerate(CELL):
    play(26+i*BEAT, 62+key, [.41,.57,.65,.73,.60,.36][i],
         [29,22,25,32,25,19][i], free=True, touch=-13)

# V. Très vif. Three trajectories. An upward fan in D, descending
# chromatic thirds over F, then an octatonic crossing over B flat.
for bar, root in enumerate((38,41,34)):
    start = 30+bar*2
    play(start, root, .72, 89+bar*4, "timpani")
    for j, x in enumerate(CELL):
        t, weight, length = gesture(start,j,2)
        v = [98,73,84,101,83,74][j]+bar*3+weight
        play(t, root+x, .239*length, v)
        play(t+.013, root+x+12, .215*length, v-18, touch=-10)
    for beat in range(3):
        sustain(start+beat*BEAT+.025, start+beat*BEAT+(.35 if beat==2 else .52), [76,65,82][bar])

for j, k in enumerate([62,69,73,76,81,78,76,81,85,88,90,93]):
    t, weight, length = gesture(30,j,4)
    play(t, k, .17*length, 74+j*1.6+weight, touch=-6)
    if j%3 != 2:
        play(t+1/12, k-7, .23*length, 63+j+weight, "harp")
for j, k in enumerate([92,91,89,86,85,83,80,79,77]):
    t, weight, length = gesture(32,j,3)
    play(t, k, .19*length, 96-j*1.5+weight)
    play(t+.016, k-(3+j%2), .17*length, 73-j+weight, touch=-10)
    if j < 8:
        play(t+1/9, k-12, .18, 74-j+weight, "harp")
# Lift the hand two pulses early to clear the stair's first downbeat.
for j, k in enumerate([70,73,76,79,82,85,88,87,84,81,78,75,72,69,66,63]):
    t, weight, length = gesture(34,j,6)
    play(t, k, .115*length, 82+13*sin(j*pi/18)+weight)
    if j%2 == 0:
        play(t+.012, 144-k, .16, 77+weight, "harp")

# VI. Escalier. Change from running triplets to a suspended, dotted
# rhythm, alternating two groups of three against three pairs in the harp.
for turn, start in enumerate(CUE["turns"][:-1]):
    root = 62+turn*4
    low = 50-8*turn
    roll(start, [low,low+7,root-4,root], .38, 106+turn*3, .015)
    play(start, root+24, .93, 75+turn*3, "glock")
    for j in range(1,6):
        t = start+[0,.45,.62,1,1.44,1.63][j]
        play(t, root+CELL[j], [.38,.115,.26,.38,.14,.23][j],
             [0,70,82,94,76,66][j]+turn*3, free=True, touch=-6)
        if j==3:
            play(t+.014, root-5, .32, 63+turn*2, free=True)
    for j in range(3):
        play(start+j*BEAT+.105, root+12+CELL[5-j], .47, 69+turn*4, "harp", free=True)
    sustain(start+.02, start+.78, 93)
    sustain(start+1.02, start+1.78, 71)

# Seven entries. Long notes pass between the two hands and the harp.
roll(42, [38,50,57,66], .55, 102, .023)
play(42, 38, 1.14, 97, "timpani")
play(42.006, 81, .93, 82, "harp")
voices = [
    ("piano",  [74,74,75,81,78,76], 109),
    ("piano",  [38,38,39,45,42,38], 83),
    ("piano",  [57,55], 62),
    ("harp",   [66,66,67,73,70,69], 84),
    ("piano",  [78,78,77,71,74,78], 81),
    ("harp",   [50,50,51,57,54,48], 78),
    ("harp",   [81,80], 82),
]
for start, (part, line, strength) in zip(CUE["branches"],voices):
    for j, key in enumerate(line):
        t = start+j*(1 if len(line)==2 else 1/3)
        if j == len(line)-1:
            length = (45.65 if len(line)==2 else 45.82)-t
        else:
            length = 1.13 if len(line)==2 else .315
        play(t, key, length, strength+[0,-9,-3,6,1,-7][j], part, touch=-7)
for i in range(5):
    sustain(42+i*BEAT+.035,42+i*BEAT+.48,67)

# VII. Le disque. Nonuplets. One, three, nine, 27 and 81 attacks.
# Split the last generation among the two hands and the harp.
for generation, start in enumerate(CUE["generations"]):
    n = min(9, 3**generation)
    for j in range(n):
        t, weight, length = gesture(start,j,n) if n==9 else (start+j*BEAT/n, [6,-6,0][j], 1)
        index = [0,1,4,13,22][generation]+j
        up = 74+CELL[index%6]
        down = 56-CELL[(index-3)%6]
        v = [91,83,86,84,78][generation]+weight
        play(t, up, .85*length*BEAT/n, v, touch=-8)
        if generation >= 3:
            play(t+.004, down, .095, v-11, touch=-7)
            play(t+.009, up-7, .16, v-24, "harp")
        if generation == 4:
            for part, key, dv in [("piano",up+12,-18), ("piano",down-12,-19),
                                  ("harp",down+12,-30), ("harp",up+4,-28),
                                  ("piano",up-5,-31), ("piano",down-5,-29)]:
                play(t+player.uniform(.002,.021), key, .101, v+dv, part, touch=-10)

# One beat to gather the two hands into the same register before the rise.
for j, k in enumerate([86,81,78,76,75,73]):
    t, weight, length = gesture(46+5*BEAT,j,6)
    play(t, k, .126*length, 84-j*3+weight, touch=-6)
    play(t+.011, 128-k, .107*length, 74-j*3+weight, touch=-8)

# VIII. Relief. The lower hand answers three pulses late in inversion
# on Ab against D. Shorten the pulse each bar, four, five, six to a beat.
# In the middle bar the six-note subject runs across the quintuplets.
pulse = 0
for beat in range(9):
    t = CUE["rise"]+beat*BEAT
    division = 4+beat//3
    top = [74,74,76,78,78,80,82,84,86][beat]
    bass = [56,56,54,52,52,50,48,46,44][beat]
    strength = [84,96,90,89,96,98,98,104,121][beat]
    sustain(t+.029,t+.47,61+beat*3)
    for j in range(division):
        when, weight, length = gesture(t,j,division)
        pos = pulse%6
        up = top+CELL[pos]
        down = bass-CELL[(pos-3)%6]
        v = strength+weight+[3,-3,0,4,-1,-2][pos]
        play(when, up, .91*length*BEAT/division, v, touch=-10+beat)
        play(when+.009, down, .86*length*BEAT/division, v-6, touch=-8+beat)
        if pos in (0,3) or beat >= 7:
            play(when+.016, up-7, .125, v-24, touch=-10)
        if (beat >= 3 and j == 0) or (beat >= 7 and j == 3):
            play(when+.012, down-12, .213, v-16)
        if beat >= 2 and (j%2 == 0 or beat >= 6) and length == 1:
            play(when+BEAT/(2*division), up-12, .18, v-25, "harp")
        pulse += 1
    if beat in (3,6,7,8):
        play(t, bass-7, .69, [0,0,0,81,0,0,86,95,116][beat], "timpani")
    if beat >= 6:
        play(t+.019, top+12, .59, [60,69,89][beat-6], "glock")
for i in range(3):
    play(50.017+i*2, 45-i*3, 1.46, 57+i*9, "harp")
    play(50.036+i*2, 69+i*4, 1.56, 49+i*9, "harp")

# Only the next loop supplies the resolution from C sharp to D.
play(58, 74, .69, 34, touch=-15)
play(59.18, 73, .55, 29, touch=-12)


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
