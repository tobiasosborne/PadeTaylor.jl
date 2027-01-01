"""A small stereo sampler and a two-channel room for Le point."""
from functools import lru_cache

import numpy as np
import pyloudnorm
import soundfile as sf
from scipy import signal, ndimage

import score
from samples import CACHE, LAYERS, ORCHESTRA, piano_path

SR = 48000
WAV = score.HERE.parent/"build/score.wav"
# At velocity 80, relative to the grand. Position from conductor's seat.
DESK = {          # dB, pan, release to -60 dB
    "piano":     (  0,     0, .32),
    "harp":      ( -6,  -.38, .81),
    "violin":    (-14,  -.39, .62),
    "viola":     (-15,   .11, .61),
    "cello":     (-13,   .35, .71),
    "glock":     (-10,   .29, 1.4),
    "timpani":   ( -4,   .12, 1.25),
}
STRINGS = {"violin", "viola", "cello"}


def db(value):
    return 10**(value/20)


@lru_cache(None)
def source(part, root, layer):
    if part == "piano":
        path = piano_path(root, layer)
    else:
        pattern, keys = ORCHESTRA[part]
        path = CACHE/"vsco"/pattern.format(keys[root])
    a, rate = sf.read(path, frames=5*SR, dtype="float32", always_2d=True)
    # Differences between libraries include octave numbering, pre-roll,
    # and more than 30 dB of level. Measure each take once, before shifting.
    block = rate//1000
    early = a[:rate//block*block]
    level = np.sqrt(np.mean(early.reshape(-1, block*a.shape[1])**2, axis=1))
    start = np.argmax(level > level.max()*(.23 if part in STRINGS else .09))
    a = a[max(0,start-3)*block:].copy()
    a *= 1/np.sqrt(np.mean(a[:int(rate*.32)]**2))
    if a.shape[1] == 1:
        a = np.repeat(a,2,axis=1)
    return a, rate


@lru_cache(None)
def shifted(part, key, layer):
    if part == "piano":
        root = 3*round(key/3)
    else:
        root = min(ORCHESTRA[part][1], key=lambda k: abs(k-key))
    raw, rate = source(part,root,layer)
    # Compensate for the two different tuning references of the mallets
    # and the plucked strings. Retain the piano's stretch and bow vibrato.
    correction = {"harp": .08, "glock": -.12}.get(part,0)
    ratio = (rate/SR)*2**((key-root+correction)/12)
    # Cubic interpolation. Roll off the top octave before pitching up.
    if ratio > 1:
        raw = signal.sosfilt(signal.butter(4, .94/ratio, output="sos"),raw,axis=0)
    p = np.arange(1, len(raw)-2, ratio)
    i = p.astype(np.int32)
    f = (p-i).astype("float32")[:,None]
    a,b,c,d = raw[i-1],raw[i],raw[i+1],raw[i+2]
    return (b+.5*f*(c-a+f*(2*a-5*b+4*c-d+f*(3*(b-c)+d-a)))).astype("float32")


def sample(note, rng):
    part, key, v = note.part, note.key, note.velocity
    gain, pan, release = DESK[part]
    layer = 0
    length = note.length
    pedal_loss = 0
    if part == "piano":
        layer = min(LAYERS, key=lambda x: abs(x-((v+note.touch)/8+.5)))
        pan = np.clip((key-63)/110,-.25,.25)
        # Depress the damper pedal before key release. High strings ring
        # freely and the bass takes appreciably longer to stop.
        for (down,depth), (up,_) in zip(score.pedal[::2],score.pedal[1::2]):
            if down <= note.time+length < up:
                # At half pedal the felt brushes the strings. The sound
                # dies more quickly under the pedal than at full lift.
                pedal_loss = max(0, 105-depth)/46 * (3.9 if key < 60 else 5.3)
                length = up-note.time
                break
        release = .38 + max(0,55-key)*.014 + max(0,key-77)*.062
        if note.time < 2 and key >= 74:
            release = min(release, .137+length*.64)
        gain += np.clip((60-key)*.115,-4,2) - max(0,key-84)*.28
    a = shifted(part,key,layer)
    # Tiny differences between strikes keep repeated hammers out of phase.
    start = rng.integers(0,43)
    a = a[start:start+round((length+release)*SR)]
    t = np.arange(len(a))/SR
    duration = min(.29,length*.30) if part in STRINGS else .0012
    env = np.sin(np.minimum(1,t/duration)*(np.pi/2))**2
    env *= np.exp(-6.91*np.maximum(0,(t-length)/release))
    if pedal_loss:
        env *= np.exp(-pedal_loss*np.clip(t-note.length,0,length-note.length))
    if part in STRINGS:
        env *= .65+.45*np.sin(np.minimum(1,t/length)*np.pi)
    env *= db(gain)*(v/80)**1.68
    return a*env[:,None]*np.sqrt([1-pan,1+pan])


def room():
    # Image reflections, followed by a diffuse tail whose treble dies
    # sooner than the low mids. Independent left and right realizations.
    rng = np.random.default_rng(177)
    t = np.arange(round(3.55*SR))/SR
    ir = np.zeros((len(t),2))
    for ch in range(2):
        white = rng.normal(size=len(t))
        mid = signal.sosfilt(signal.butter(2,2650,fs=SR,output="sos"),white)
        bass = signal.sosfilt(signal.butter(2,650,fs=SR,output="sos"),white)
        tail = (.58*white*np.exp(-6.91*t/1.34) + 1.9*mid*np.exp(-6.91*t/2.39)
                + 1.46*bass*np.exp(-6.91*t/2.89))
        tail *= np.clip((t-.028)/.048,0,1)
        ir[:,ch] = tail*(.39/np.linalg.norm(tail))
        for ms, gain in [(13,.16),(19,-.13),(27,.12),(38,.10),(48,-.09),(57,.08),(72,.065),(93,-.046)]:
            ir[round((ms+rng.uniform(-2.2,2.2))*SR/1000),ch] += gain
    return ir


def perform():
    rng = np.random.default_rng(669432)
    # Restart at the stair with the same sample offsets as 6c0b4ea.
    closing = np.random.default_rng(669432)
    closing.integers(0,43,size=404)
    ir = room()
    mix = np.zeros((60*SR,2))
    # Render the two new held bows on their own return. Let their room
    # sound die away just before the disc so it cannot change the take.
    for first,last in [(0,2),(2,56),(56,60),(42,46)]:
        support = (first == 42)
        dry = np.zeros(((last-first)*SR,2))
        send = np.zeros_like(dry)
        for n in score.notes:
            if not first <= n.time < last or n.length == 0:
                continue
            offset = round((n.time-first)*SR)
            preparation = n.time == 42 and n.part in STRINGS
            if preparation != support:
                continue
            take = closing if n.time >= 36 and not support else rng
            a = sample(n,take)[:len(dry)-offset]
            dry[offset:offset+len(a)] += a
            send[offset:offset+len(a)] += a*(1.04 if n.part=="piano" else 1.34)
        wet = signal.oaconvolve(.74*send+.26*send[:,::-1], ir, axes=0)
        # Temper close-mic hammer noise while keeping the piano forward.
        warm = signal.sosfilt(signal.butter(1,4300,fs=SR,output="sos"),dry,axis=0)
        dry = .64*dry+.36*warm+wet[:len(dry)]
        if support:
            dry[-SR//2:] *= np.cos(np.linspace(0,np.pi/2,SR//2))[:,None]**2
        elif last == 60:
            # Wrap the returning D's room tone under the next hammer.
            mix[:len(wet)-len(dry)] += wet[len(dry):]
        else:
            # Cut even the hall at the frame. Only a sub-frame de-click.
            dry[-144:] *= np.cos(np.linspace(0,np.pi/2,144))[:,None]**2
        mix[first*SR:last*SR] += dry
    return mix


def master(mix):
    # Linked look-ahead peak reduction. Only touch the crests. Iterate on
    # the gated loudness because peak reduction also changes the gate.
    meter = pyloudnorm.Meter(SR)
    target = -14
    # Repeat the two gain stages measured on 6c0b4ea. Recomputing the
    # input trim for a different flight changes which peaks are limited
    # in the disc. Rebalance only if the new master falls out of range.
    gains = [-26.447883946248638, .17049094660953656]
    for stage in range(5):
        mix *= db(gains[stage])
        peak = np.max(abs(mix),axis=1)
        guard = ndimage.maximum_filter1d(peak, size=round(.018*SR))
        gain = np.minimum(1,db(-1.32)/np.maximum(guard,1e-8))
        gain = ndimage.uniform_filter1d(gain,size=round(.015*SR))
        mix *= gain[:,None]
        if stage == 0:
            continue
        level = meter.integrated_loudness(mix)
        if abs(target-level) <= .44:
            break
        gains.append(target-level)
    return mix


if __name__ == "__main__":
    score.midi()
    mix = master(perform())
    sf.write(WAV,mix,SR,subtype="PCM_24")
    print(f"{WAV}  {len(mix)/SR:.3f} s")
