#!/bin/bash
# run groups in parallel
cd /home/tobias/.t3/worktrees/PadeTaylor.jl/t3-fa1c35a5-996946333cec1a16
scripts/cap julia --project=. -e 'using PadeTaylor' || exit 1
for g in "$@"; do scripts/cap timeout -k 10 400 julia --project=. -e "using Pkg; Pkg.test(; test_args=[\"$g\"])" > /tmp/test_$g.log 2>&1 & done; wait
for g in "$@"; do echo "=== $g"; grep -v "^ *\[\|Status\|Updating\|Precomp\|✓" /tmp/test_$g.log | grep -n "Fail\|Error\|Test Summary\|passed\|at /\|Expression\|Evaluated\|^.*| " | head -${LINES_MAX:-40} | cut -c1-220; done
