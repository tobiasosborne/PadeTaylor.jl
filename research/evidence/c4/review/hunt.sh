#!/bin/sh
# Every family for SECONDS in COPIES processes of one thread, from seed START.
#
#     scripts/cap research/evidence/c4/review/hunt.sh SECONDS START COPIES
#
# The heap of each process is kept small: the processes share the memory that scripts/cap allows.
set -eu
here=research/evidence/c4/review
for copy in $(seq 1 "$3"); do
    for family in 1 2 3 4 5 6 7; do
        julia --startup-file=no --heap-size-hint=500M --project=. -t1 $here/hunt.jl $family "$1" $(($2 + copy * 10000000)) &
    done
    julia --startup-file=no --heap-size-hint=500M --project=. -t1 $here/ellipse.jl "$1" $(($2 + copy * 10000000)) &
done
wait
