"""Measure the actual file, independent of the sampler's note list."""
import json
from pathlib import Path
import subprocess

import mido
import numpy as np
import pyloudnorm
import soundfile as sf

film = Path(__file__).resolve().parents[1]
cues = json.loads((film/"cues.json").read_text())
cuts = sorted(cues["cuts"] + [cues["rise"],cues["poles"]["to"]])
wav = film/"build/score.wav"
info = sf.info(wav)
print(f"{info.frames} frames, {info.samplerate} Hz, {info.channels} channels, {info.subtype}, "
      f"{info.duration:.3f} s")
if (info.frames,info.samplerate,info.channels,info.subtype) != (2880000,48000,2,"PCM_24"):
    raise SystemExit("Unexpected WAV format or length")
y, sr = sf.read(wav)
meter = pyloudnorm.Meter(sr)


def attack(cue):
    # Positive spectral flux in 12 ms Hann windows at 1 ms hops. Compare
    # to the preceding 4 ms and look ±80 ms, well beyond the tolerance.
    ms = sr//1000
    centers = np.arange(-84,81)
    index = cue*sr + centers[:,None]*ms + np.arange(-12*ms,12*ms)
    audio = y[index % len(y)]
    if cue in (2,56):
        # The loudest transient here belongs to the *previous* shot.
        # Locate the dead cut by the sharpest 12 ms power drop, then
        # measure where the new bass emerges from its floor.
        left, right = np.split(audio,2,axis=1)
        power = lambda a: np.mean(a*a,axis=(1,2))+1e-16
        drop = power(left)/power(right)
        if max(drop) < 4:
            raise SystemExit(f"No dead cut near {cue} s")
        edge = centers[np.argmax(drop)]
        block = y[cue*sr+(edge-5)*ms:cue*sr+(edge+40)*ms].reshape(45,ms,2)
        energy = power(block)
        floor = np.argmin(energy[:11])
        rise = np.flatnonzero(energy[floor:] > max(energy[floor:])*10**(-15/10))
        if not len(rise) or max(energy[floor:]) < 1e-9:
            raise SystemExit(f"No bass attack after cut at {cue} s")
        return edge-5+floor+rise[0]
    center = audio[:,6*ms:18*ms]
    spectrum = abs(np.fft.rfft(center*np.hanning(12*ms)[None,:,None],axis=1))
    # Compress magnitude so a strong sinusoid does not mask the hammer noise.
    mag = np.log(.002+spectrum)
    flux = np.maximum(0,mag[4:]-mag[:-4]).sum(axis=(1,2))
    return centers[4+np.argmax(flux)]


# Multiple strikes can collapse to one time in the solver data. Verify
# those counts and the disc's simultaneous voices in the MIDI as well.
midi = mido.MidiFile(film/"score/score.mid")
starts = []
time = 0
for event in midi:
    time += event.time
    if event.type == "note_on" and event.velocity:
        starts.append((time, event.note))
steps = [t for t,key in starts if t < 2.0001 and key in (74,75)]
ok = len(steps) == len(cues["solver_steps"]) and np.allclose(
    steps, cues["solver_steps"], rtol=0, atol=.00006)
for key, start, end in [("taylor_rings",4,6), ("chart_plates",6,10), ("first_charts",10,14)]:
    times = [t for t,_ in starts if start <= t < end]
    if len(times) != len(cues[key]) or not np.allclose(times, cues[key], rtol=0, atol=.00006):
        raise SystemExit(f"MIDI mismatch at {key}")
# The camera crosses one pole per semiquaver, with one bass per bar.
flight = [(t,k) for t,k in starts if 30 <= t < 36]
right = [(t,k) for t,k in flight if k >= 60]
left = [(t,k) for t,k in flight if k < 60]
if (len(right) != 36 or len(left) != 3 or
        not np.allclose([t for t,_ in right], 30+np.arange(36)/6, rtol=0, atol=.00006) or
        not np.allclose([t for t,_ in left], [30,32,34], rtol=0, atol=.00006) or
        [k for _,k in right] != [k for _,k in right[:4]]*9):
    raise SystemExit("Flight does not track the pole lattice")
edges = cues["generations"]+[round(cues["generations"][0]+5*cues["beat"],4)]
counts = [sum(a<=t<b for t,_ in starts) for a,b in zip(edges,edges[1:])]
ok &= counts == [1,3,9,27,81]
print(f"MIDI solver steps {len(steps)}, disc generations {counts}")
print("cue (s)   attack (s)   error (ms)   section (s)     LUFS")
for i, cue in enumerate(cuts):
    delay = attack(cue)
    ok &= abs(delay) <= 30
    section = "loop to 0"
    if i+1 < len(cuts):
        end = cuts[i+1]
        level = meter.integrated_loudness(y[cue*sr:end*sr])
        section = f"{cue:2d}–{end:2d}         {level:6.2f}"
    print(f"{cue:7.3f}   {cue+delay/1000:10.3f}   {delay:+10d}    {section}")

rise = [round(sr*(cues["rise"]+i*cues["beat"])) for i in range(10)]
levels = [meter.integrated_loudness(y[a:b]) for a,b in zip(rise,rise[1:])]
print("Relief, LUFS per beat", " ".join(f"{level:.1f}" for level in levels))
if not levels[-1] > max(levels[:-1]):
    raise SystemExit("The relief must peak on its last beat")
scan = subprocess.run(["ffmpeg","-hide_banner","-nostats","-i",str(wav),
                       "-af","loudnorm=print_format=json","-f","null","-"],
                      capture_output=True,text=True,check=True)
stats = json.JSONDecoder().raw_decode(scan.stderr[scan.stderr.rindex("{"):])[0]
loudness, peak = float(stats["input_i"]), float(stats["input_tp"])
print(f"Integrated {loudness:.2f} LUFS, true peak {peak:.2f} dBTP, range {stats['input_lra']} LU")
if not (ok and abs(loudness+14) <= .5 and peak <= -1):
    raise SystemExit("Outside cue, MIDI or loudness limits")
