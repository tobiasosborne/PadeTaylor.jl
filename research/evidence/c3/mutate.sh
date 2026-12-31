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
    # Run the selected named testset unchanged. A missing test or an
    # exception during setup cannot count as a killed mutation.
    awk -v name="$tests" '
        /^@testset / { active = index($0, "\"" name "\"")>0 }
        active { print }
        /^end$/ { active=0 }
    ' test/approximants/{directions,numerics}.jl >"$tmp/case.jl"
    test -s "$tmp/case.jl" || { echo "missing test $tests"; exit 1; }
    if scripts/cap julia --project=. --startup-file=no -e '
        include(ARGS[1])
        using .PadeTaylor, Test
        const Q = Rational{BigInt}
        include("test/approximants/weierstrass.jl")
        @testset failfast=true "mutation" begin
            include(ARGS[2])
        end' "$tmp/src/PadeTaylor.jl" "$tmp/case.jl" >"$tmp/log" 2>&1; then
        echo "survived $label"; exit 1
    fi
    cp "src/$file" "$target"
    grep -m1 'Test Failed' "$tmp/log" | sed -E "s|: Test Failed.*| - $label|" ||
        { head -14 "$tmp/log"; exit 1; }
}
mutate build 'abs2(q[n + 1]) / abs(invcorner)' 'zero(S)' 'Bordered solve and noise' 'drop right border'
mutate build 'left * (left / abs(schur))' 'zero(S)' 'Bordered solve and noise' 'drop left border'
mutate build 'A[n + 2, i] = -f[k + 1]' 'A[n + 2, i] = f[k + 1]' 'Bordered solve and noise' 'reverse LU right hand side'
mutate profile 'g = gcd(g, k - start)' 'g = 1' 'Occupied powers' 'ignore lattice'
mutate profile 'power = N + gap' 'power = N + 1' 'Occupied powers' 'miss first occupied power'
mutate profile 'p.projected && (a +=' 'false && (a +=' 'Gaps and their uncertainty' 'ignore projection discrepancy'
mutate profile 'min(last, i + 3)' 'i' 'Gaps and their uncertainty' 'one-sided tail window'
mutate profile 'v += abs(s * _weight(ws.data[N + 2 - k], b * (N + 1 - k)))' 'v += zero(e)' 'Bordered solve and noise' 'delete spread noise'
mutate profile 'base = max(base, e * _amp(u, 1, b), e * _amp(u, 2, b))' 'base = e * _amp(u, 0, b)' 'Bordered solve and noise' 'delete centre sensitivity'
mutate profile 'w[2] + w[3] / q' 'w[2] + w[3]' 'Gaps and their uncertainty' 'drop second reciprocal'
mutate profile 'stationary || mismatch' 'stationary && mismatch' 'Resolved and unresolved features' 'require both density alarms'
mutate domains 'return _segment(p, d.tolerance, t / r, r) == r' 'return true' 'Disc and connected rays' 'admit disconnected points'
mutate domains '_zero_inside(p, r) && return zero(r)' 'false && return zero(r)' 'Disc and connected rays' 'ignore interior poles'
mutate roots 'count >= 3 && return axis' 'false && return axis' 'Resolved and unresolved features' 'suppress cut recognition'
mutate roots '!p.supported && (p.small_residue || p.near_zero)' '(p.small_residue || p.near_zero)' 'Resolved and unresolved features' 'ignore weak pole evidence'
mutate roots 'err += δ * ((a.order + 1)' 'err += 0 * δ * ((a.order + 1)' 'Weierstrass circle and honesty slice' 'report only polynomial uncertainty'
