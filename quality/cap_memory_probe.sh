#!/usr/bin/env bash
# Exercise the production cap at a smaller limit in a separate slice.
set -euo pipefail
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
systemctl --user show-environment >/dev/null
scratch=$(mktemp -d)
trap 'rm -r "$scratch"' EXIT

sed 's/ptquality\.slice/ptqualityprobe.slice/g; s/MemoryMax=30G/MemoryMax=128M/' "$root/scripts/cap" > "$scratch/cap"
chmod +x "$scratch/cap"
cat > "$scratch/resident.py" <<'PY'
from pathlib import Path
import sys
import time

group = Path("/sys/fs/cgroup" + Path("/proc/self/cgroup").read_text().strip()[3:]).parent
assert group.name == "ptqualityprobe.slice"
assert int((group / "memory.max").read_text()) == 128 * 1024**2
print(group.name, (group / "memory.max").read_text().strip(), flush=True)
Path(sys.argv[1]).touch()
while not Path(sys.argv[2]).exists():
    time.sleep(0.01)
resident = bytearray(80 * 1024**2)
time.sleep(2)
events = dict(line.split() for line in (group / "memory.events").read_text().splitlines())
print(len(resident), "resident bytes, OOM kills", events["oom_kill"], flush=True)
assert int(events["oom_kill"]) > 0
PY
"$scratch/cap" timeout 10s python3 "$scratch/resident.py" "$scratch/a" "$scratch/b" &
first=$!
"$scratch/cap" timeout 10s python3 "$scratch/resident.py" "$scratch/b" "$scratch/a" &
second=$!
first_status=0
second_status=0
wait "$first" || first_status=$?
wait "$second" || second_status=$?
printf 'Exit codes %s %s\n' "$first_status" "$second_status"
[[ $first_status == 0 && $second_status == 137 || $first_status == 137 && $second_status == 0 ]]
