"""Install data files only. Both libraries live outside the source tree."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote
import hashlib
import subprocess
import tarfile
import tempfile

CACHE = Path.home() / ".cache/padetaylor-film"
VSCO = "https://raw.githubusercontent.com/sgossner/VSCO-2-CE/52ceb8232052f43e60090dbdccc6eff7d0252ac2/"
ORCHESTRA = {
    # MIDI key, as recorded (the string players use C3 for middle C).
    "cello": ("Strings/Cello Section/susvib/susvib_{}_v3_1.wav",
              {36:"C1",40:"E1",43:"G1",47:"B1",50:"D2",53:"F2",57:"A2",60:"C3"}),
    "viola": ("Strings/Viola Section/susvib/ViolaEns_susvib_{}_v1_1.wav",
              {48:"C2",52:"E2",55:"G2",59:"B2",62:"D3",65:"F3",69:"A3",72:"C4"}),
    "violin": ("Strings/Violin Section/susVib/VlnEns_susVib_{}_v2.wav",
               {55:"G2",59:"B2",62:"D3",66:"F#3",69:"A3",72:"C4",76:"E4",79:"G4",83:"B4",86:"D5"}),
    "tremolo": ("Strings/Violin Section/Trem/VlnEns_Trem_{}_v2.wav",
                {69:"A3",72:"C4",76:"E4",79:"G4",83:"B4",86:"D5"}),
    "harp": ("Strings/Harp/KSHarp_{}_mf.wav",
             {38:"D2",45:"A2",48:"C3",52:"E3",55:"G3",59:"B3",62:"D4",65:"F4",
              69:"A4",72:"C5",76:"E5",79:"G5",83:"B5"}),
    "glock": ("Percussion/Glock/glock_medium_{}.wav",
              {79:"G4",84:"C5",91:"G5",96:"C6"}),
    "timpani": ("Percussion/Timpani/Timpani{}_Hit_v3_rr1_Sum.wav", {41.45:1,46.85:2,49.45:3}),
}


def download(url, dest):
    if dest.exists():
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as folder:
        tmp = Path(folder)/dest.name
        subprocess.run(["curl", "--http1.1", "-fsSL", "--retry", "4", "--retry-all-errors",
                        "--max-time", "120", url, "-o", str(tmp)], check=True)
        tmp.replace(dest)
    return dest


def orchestral_sample(path):
    return download(VSCO + quote(path), CACHE/"vsco"/path)


def fetch_orchestra():
    paths = [pattern.format(key) for pattern, keys in ORCHESTRA.values() for key in keys.values()]
    with ThreadPoolExecutor(8) as pool:
        list(pool.map(orchestral_sample, paths))


LAYERS = {
    2: "06780c1e5c2f5af6380be80dece7edd088d3a1a9d64e72277f674b5f8dfea99a",
    4: "d4109ec1b6e7c9fe10eeff53195b386cb7225b74675c1c17a03a8e8ab094faed",
    6: "e6231e57d00db22457d2f4c9270165bd648a121d9abb063df5f97bfb56e82f03",
    8: "53e86caef9fc0696ea293a62fa0b0b1cfce21c9a035d65fa0190ad24da2252d3",
    10: "b8453347f8fab61f8c087b3868cce7f1ef26655fab373b4b2dfbae1aa7e86f32",
    12: "e1c3182e8b0c6d055ee544fc3b3693c00d9e36c24a0a4e5c0eda2486fbcfedbd",
    14: "50f7b90452f723f1c618d6bb3c5c75f67a56bfe8c8d81d4f4892d7066aa2c8fa",
    16: "966ef73262a0c5403eb9a9bb07adfe89ba53e84bfefc1fe953bf250c821662a0",
}


def piano_path(key, layer):
    name = ("C", "D#", "F#", "A")[key % 12 // 3]
    return CACHE/f"piano{layer}"/f"{name}{key//12-1}v{layer}.ogg"


def piano_layer(layer):
    target = CACHE/f"piano{layer}"
    if target.exists():
        return
    name = f"piano-velocity{layer}"
    packed = download(f"https://registry.npmjs.org/@audio-samples/{name}/-/{name}-1.0.5.tgz",
                      CACHE/f"layer{layer}.tgz")
    if hashlib.sha256(packed.read_bytes()).hexdigest() != LAYERS[layer]:
        packed.unlink()
        raise ValueError(f"Bad checksum for {name}")
    with tempfile.TemporaryDirectory(dir=CACHE) as folder, tarfile.open(packed) as tar:
        for key in range(21, 109, 3):
            file = piano_path(key, layer).name
            member = tar.getmember("package/audio/" + file)
            if not member.isfile():
                raise ValueError(file)
            (Path(folder)/file).write_bytes(tar.extractfile(member).read())
        Path(folder).rename(target)


if __name__ == "__main__":
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(piano_layer, LAYERS))
    fetch_orchestra()
