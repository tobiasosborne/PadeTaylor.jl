#!/usr/bin/env bash
# Run from the repository root. Mutations never write to the checkout.
set -euo pipefail
tmp=$(mktemp -d)
trap 'rm -r -- "$tmp"' EXIT
cp -R src "$tmp/src"
mutate() {
    local file="approximants/$1.jl" before="$2" after="$3" tests="$4" label="$5"
    local target="$tmp/src/$file"
    cp "src/$file" "$target"
    if [[ $(grep -Fc -- "$before" "$target") != 1 ]]; then
        echo "non-unique mutation $label"; exit 1
    fi
    BEFORE="$before" AFTER="$after" perl -pi -e 's/\Q$ENV{BEFORE}\E/$ENV{AFTER}/' "$target"
    if scripts/cap julia --project=. --startup-file=no -e '
        include(ARGS[1])
        using .PadeTaylor, Test
        const Q = Rational{BigInt}
        include("test/approximants/weierstrass.jl")
        @testset failfast=true "mutation" begin
            include("test/approximants/" * ARGS[2] * ".jl")
        end' "$tmp/src/PadeTaylor.jl" "$tests" >"$tmp/log" 2>&1; then
        echo "survived $label"; exit 1
    fi
    cp "src/$file" "$target"
    grep -m1 'Test Failed' "$tmp/log" | sed -E "s|: Test Failed.*| - $label|" ||
        { head -14 "$tmp/log"; exit 1; }
}
mutate build 'm + i + 1 >= j ? f[m + i + 2 - j]' 'm + i >= j ? f[m + i + 1 - j]' algebra 'shift convolution rows'
mutate build 'q[i + 1] = s / i' 'q[i + 1] = -s / i' algebra 'reverse tau recurrence'
mutate evaluate 'x = x * j / R' 'x = x / R' algebra 'drop factorial'
mutate build '((u[i] * R) * R)' '(u[i] * R)' algebra 'drop second scale'
mutate roots '_feature(a, r, r.count, lead' '_feature(a, r, 1, lead' diagnostics 'lose multiplicity'
mutate build 'abs(A[i, j]) > tol.rank * scale' 'abs(A[i, j]) < tol.rank * scale' diagnostics 'invert rank criterion'
mutate profile 'return r + p.tail' 'return r - p.tail' numerics 'decreasing truncation'
mutate radius 'x - round(x)' 'x - ceil(x)' diagnostics 'biased pole classification'
mutate roots 'small = abs(lead) <=' 'small = abs(lead) >' diagnostics 'invert residue warning'
