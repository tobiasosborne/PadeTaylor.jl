#!/usr/bin/env bash
# Stills of the film, for looking at while it is made: film/shot.sh [ss] t1 t2 … writes film/build/still/<t>.png
cd "$(dirname "$0")/.."; ss=$1; shift; mkdir -p film/build/still
R=${RENDER:-$HOME/.claude/skills/design-package/scripts/render.mjs}
for t in "$@"; do scripts/cap node "$R" shot film/film.html "film/build/still/$t.png" --w 1080 --h 1920 --dpr 1 --query "ss=$ss&t=$t" --do 'while(!window.filmReady) await new Promise(r=>setTimeout(r,50)); await window.seek('$t')' & done; wait
