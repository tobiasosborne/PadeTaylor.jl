#!/bin/sh
# Run agreement.jl on N configurations of a family, in P processes, and add up the tables.
#
#     research/evidence/c4/run.sh FAMILY N P [quick]
set -eu
cd "$(dirname "$0")/../../.."
family=$1 n=$2 p=$3 mode=${4:-}
dir=$(mktemp -d)
i=0
while [ "$i" -lt "$p" ]; do
    scripts/cap julia --project=. -t1 research/evidence/c4/agreement.jl "$family" \
        $((i * n / p + 1)) $(((i + 1) * n / p)) $mode > "$dir/$i" 2>&1 &
    i=$((i + 1))
done
wait
awk -v family="$family" '
    /configurations/ { n += $6; q += $8; ok += 1 }
    / +[0-9]+ +[0-9]+ +[0-9]+ +[0-9]+/ {
        k = substr($0, 1, 18); if (!(k in c)) order[++m] = k
        split(substr($0, 19), v); c[k] += v[1]; s[k] += v[2]; x[k] += v[3]; w[k] += v[4]
        next }
    !/covered +hole seen/ { print "COMPLAINT", $0 }
    END {
        printf "%-18s %9s %9s %9s %9s\n", family, "covered", "hole seen", "missed", "wrong"
        for (i = 1; i <= m; i++) { k = order[i]; if (k !~ /^total/) printf "%s %9d %9d %9d %9d\n", k, c[k], s[k], x[k], w[k] }
        k = "total             "
        printf "%s %9d %9d %9d %9d   %d configurations from %d processes, %d covers also proved by subdivision\n", k, c[k], s[k], x[k], w[k], n, ok, q }
' "$dir"/*
rm -r "$dir"
