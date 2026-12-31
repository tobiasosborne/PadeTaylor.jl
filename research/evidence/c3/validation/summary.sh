#!/usr/bin/env bash
# Summarise the per-point trials without rounding the pass decision.
set -euo pipefail
cd "$(dirname -- "$0")"
for file in "$@"; do
    echo "$file"
    awk '
      $1 ~ /^(Float64|BigFloat)$/ {
          k=$1 " " $2 " " $4
          total[k]++; passed[k]+=($11=="pass"); rejected[k]+=($11=="reject")
          if($10+0>bad[k])bad[k]=$10
      }
      END {
          for (k in total) printf "%s %d/%d rejected=%d max_read_miss_pct=%g\n", k,passed[k],total[k],rejected[k],bad[k]
      }
    ' "$file" | LC_ALL=C sort
done
