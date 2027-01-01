#!/usr/bin/env bash
# A contact sheet of stills: film/sheet.sh out.png columns a.png b.png …
out=$1; c=$2; shift 2; n=$#; args=(); for f in "$@"; do args+=(-i "$f"); done
ffmpeg -v error -y "${args[@]}" -filter_complex "$(for ((i=0;i<n;i++)); do printf '[%d]scale=360:-1,pad=370:650:5:5:0x888888[a%d];' $i $i; done)$(for ((i=0;i<n;i++)); do printf '[a%d]' $i; done)xstack=inputs=$n:fill=0x888888:layout=$(for ((i=0;i<n;i++)); do printf '%s%d_%d' "$([ $i -gt 0 ] && echo '|')" $((i%c*370)) $((i/c*650)); done)" -frames:v 1 "$out"
