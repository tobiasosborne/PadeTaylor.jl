#!/usr/bin/env bash
# Judge the package at PROJECT on all sets and write the summary and the failing rows.
# Usage: research/evidence/c3/tails/run.sh PROJECT BANK_DIR > OUTPUT
# The banks take a few minutes to make, once. They are shared between versions of the package.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../../../.." && pwd)
project=$1 bank=$2
sets=${SETS:-"first15 holdout confirm audit author fresh near unseen final"}
rows=$(mktemp -d)
mkdir -p "$bank"
for s in $sets; do
    [ -f "$bank/$s.jls" ] || "$root/scripts/cap" julia --project="$root" "$here/bank.jl" "$s" "$bank/$s.jls" >&2 &
done
wait
for s in $sets; do
    "$root/scripts/cap" julia --project="$project" "$here/study.jl" "$bank/$s.jls" > "$rows/$s.txt" &
done
wait
echo "set field kernel | clean: passed/rows | rounded: passed/rows | false reads of points in the read domain"
for s in $sets; do
    for T in Float64 BigFloat; do
        for k in T P τ; do
            awk -v s="$s" -v T="$T" -v k="$k" '$1==s && $2==T && $5==k {
                n[$3]++; p[$3]+=($8=="pass"); f+=$10; i+=$12
            } END { if (n["clean"]) printf "%s %s %s | %d/%d | %s | %d of %d\n", s, T, k,
                p["clean"], n["clean"], n["rounded"] ? p["rounded"]+0 "/" n["rounded"] : "-", f, i }' "$rows/$s.txt"
        done
    done
done
echo
echo "rows that do not pass, or with false reads"
head -n 1 "$rows/first15.txt" 2>/dev/null || true
for s in $sets; do awk 'NR>1 && ($8!="pass" || $10>0)' "$rows/$s.txt"; done
echo
cat "$rows"/*.txt | awk '$8 ~ /pass|UNDER|OVER|reject/ {n++; c[$8]++; if ($10>0) f++; t+=$10}
    END {printf "total %d rows: %d pass, %d under, %d over, %d rejected density. %d rows with false reads, %d points\n",
        n, c["pass"], c["UNDER"], c["OVER"], c["reject"], f, t}'
rm -r "$rows"
