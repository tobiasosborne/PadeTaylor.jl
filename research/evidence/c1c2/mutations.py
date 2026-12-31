"""Break the implementation of C1 and C2 on purpose and check that the suite notices.

    scripts/cap python3 -I research/evidence/c1c2/mutations.py ENVIRONMENT

ENVIRONMENT is a Julia project with Test, SpecialFunctions and StaticArrays.
Every mutation is one replacement in a copy of `src/`. Only the test files named
with it are run. The copies live in a temporary directory.
"""
import concurrent.futures, pathlib, re, shutil, subprocess, sys, tempfile

ROOT = pathlib.Path(__file__).resolve().parents[3]
EVERY_SERIES = ["series/exact", "series/numeric", "series/interface"]
EVERY_JET = ["jets/exact", "jets/solutions", "jets/numeric", "jets/covariance", "jets/workspace", "jets/failures", "jets/compiled"]
MUTATIONS = [
    ("none", "src/PadeTaylor.jl", "", "", ["series/exact", "jets/exact"]),
    ("product drops a_k b_0", "src/series/kernels.jl", "conv(a, 1, b, k + 1, k + 1)", "conv(a, 1, b, k + 1, max(k, 1))", ["series/exact"]),
    ("square forgets the middle term", "src/series/kernels.jl", "iseven(k) && (s = muladd(m, m, s))", "k % 4 == 0 && (s = muladd(m, m, s))", ["series/exact"]),
    ("chain rule divides by k + 1", "src/series/kernels.jl", "conv(θ, 2, y, k, k) / k", "conv(θ, 2, y, k, k) / (k + (k > 9))", ["series/exact"]),
    ("Miller weight off by one", "src/series/kernels.jl", "(r1 * j - k) * a[j + 1]", "(r1 * j - k + (j == 1)) * a[j + 1]", ["series/exact"]),
    ("16-term block reads one entry twice", "src/series/kernels.jl", "a[i + 4q - 2], b[j - 4q + 2]", "a[i + 4q - 3], b[j - 4q + 3]", ["series/numeric"]),
    ("machine square rounds in Float32", "src/series/kernels.jl", "return muladd(twice, a[k + 1], s) # the", "return muladd(twice, k == 30 && a[1] isa Float64 ? Float64(Float32(a[k + 1])) : a[k + 1], s) # the", ["series/numeric"]),
    ("one superfluous addition", "src/series/kernels.jl", "        s += s\n", "        s = s + s + zero(s)\n", ["series/interface"]),
    ("rescaling loses an exponent", "src/series/reparametrise.jl", "shift(p, -r), q + r + e", "shift(p, -r), q + e", ["series/numeric"]),
    ("reversion with the wrong power", "src/series/reparametrise.jl", "powcoeff(h, p, -k, j)", "powcoeff(h, p, -k + (k == 7), j)", ["series/exact"]),
    ("integration constant of the jet off by one", "src/jets/jet.jl", "prod(k + l for l in 1:D)", "prod(k + l + (k > 20) for l in 1:D)", ["jets/exact"]),
    ("units change after the last sweep", "src/jets/jet.jl", "sweep == components(s) && break", "sweep > components(s) && break", ["jets/failures", "jets/covariance"]),
    ("unit of a chain factor ignored", "src/jets/units.jl", "b.units[op.e] + b.units[op.y] - b.units[i]", "b.units[op.e] - b.units[i]", ["jets/covariance"]),
    ("unit of a square not doubled", "src/jets/units.jl", "clamp_unit(2 * b.units[op.a])", "clamp_unit(b.units[op.a])", ["jets/covariance"]),
    ("logarithm of the unit forgotten", "src/jets/units.jl", "e * log(scalartype(T)(2)) #", "0 * log(scalartype(T)(2)) #", ["jets/numeric"]),
    ("trace is not compared at the germ", "src/jets/jet.jl", "agree(recorded, values[l], magnitude(w, i, recorded)) ||", "true ||", ["jets/failures"]),
    ("trace is not repeated", "src/problems/trace.jl", "tape == again ||", "true ||", ["jets/failures"]),
    ("swallowed failure is lost", "src/problems/trace.jl", "    rec.failure === nothing || throw(rec.failure)\n    outputs", "    outputs", ["jets/failures"]),
    ("cancelling subexpressions merged", "src/problems/trace.jl", "fold(*, c, w) for (i, w)", "w for (i, w)", ["jets/exact", "jets/solutions"]),
    ("Newton's Jacobian cut at order 3", "src/jets/doubling.jl", "conv(J[i, j], 1, δ[j], k + 1, k + 1)", "conv(J[i, j], 1, δ[j], k + 1, min(k + 1, 3))", ["jets/solutions"]),
    ("Newton's solution is not checked", "src/jets/doubling.jl", "    check_solution(problem, c, R, y)\n", "", ["jets/failures"]),
    ("tie between branches decided silently", "src/jets/local.jl", "x == y && !settled && throw", "false && throw", ["jets/failures"]),
    ("fixed and movable singularities confused", "src/problems/tape.jl", "return !(op isa Union{Component, Derivative}) &&", "return !(op isa Derivative) &&", ["jets/failures"]),
    ("cost formula off by one", "src/jets/cost.jl", "OperationCount(k, 0, 1, k)", "OperationCount(k, 0, 1, k - 1)", ["jets/workspace"]),
    ("boxed value in the hot loop", "src/jets/jet.jl", "    return run_machine!(tape", "    push!(Any[], gains)\n    return run_machine!(tape", ["jets/workspace"]),
    ("order and size confused in the walk", "src/problems/tape.jl", "lowest(s::NTuple{2, Int}) = s[2]", "lowest(s::NTuple{2, Int}) = max(s[1], s[2])", ["jets/exact"]),
    ("compiled code differs from the walk", "src/jets/push.jl", ":($unew = $src_v * ($g_sym * rk))", ":($unew = ($src_v * $g_sym) * rk)", ["jets/workspace"]),
    # Added in review.
    ("sqrt: middle term only for k%4==0", "src/series/kernels.jl", "        if iseven(k)\n            m = s[k ÷ 2 + 1]", "        if k % 4 == 0\n            m = s[k ÷ 2 + 1]", EVERY_SERIES),
    ("sqrt: factor 2 at k=1", "src/series/kernels.jl", "return x / (s[1] + s[1])", "return k == 1 ? x / s[1] : x / (s[1] + s[1])", EVERY_SERIES),
    ("divcoeff: drops highest term k>=20", "src/series/kernels.jl", "(a[k + 1] - conv(b, 2, q, k, k)) / b[1]", "(a[k + 1] - conv(b, 2, q, k, k - (k >= 20))) / b[1]", EVERY_SERIES),
    ("invcoeff: b0=1 assumed", "src/series/kernels.jl", "return -conv(b, 2, q, k, k) / b[1]", "return -conv(b, 2, q, k, k)", EVERY_SERIES),
    ("log: divisor 1 assumed", "src/series/kernels.jl", "return @inbounds x / a[1]", "return x", EVERY_SERIES),
    ("Miller: a0 = 1 assumed", "src/series/kernels.jl", "return s / (k * a[1])", "return s / k", EVERY_SERIES),
    ("theta weight wrong at order 30", "src/series/kernels.jl", "@inbounds k * a[k + 1]\n\n", "@inbounds (k == 30 ? 29 : k) * a[k + 1]\n\n", EVERY_SERIES + EVERY_JET),
    ("sqr k=2 middle term", "src/series/kernels.jl", "k == 2 && return muladd(twice, a[3], m * m)", "k == 2 && return muladd(twice, a[3], a[1] * m)", EVERY_SERIES),
    ("var: R sign lost", "src/jets/units.jl", "b.weights[op.w + 1] = shift(convert(T, p.mantissa), p.exponent - e)", "b.weights[op.w + 1] = shift(convert(T, abs(p.mantissa)), p.exponent - e)", EVERY_JET),
    ("var: R^2 on z", "src/jets/units.jl", "b.weights[op.w + 1] = shift(convert(T, p.mantissa), p.exponent - e)", "b.weights[op.w + 1] = shift(convert(T, p.mantissa), p.exponent - e) * p.mantissa", EVERY_JET),
    ("gain: R^1 for order d >= 3", "src/jets/jet.jl", "repeated_product(p.mantissa, lowest(s))", "repeated_product(p.mantissa, min(lowest(s), 2))", EVERY_JET),
    ("gain exponent d-1 for d>=3", "src/jets/jet.jl", "shift(m, lowest(s) * p.exponent +", "shift(m, min(lowest(s), 2) * p.exponent +", EVERY_JET),
    ("derivative weight: R power", "src/jets/units.jl", "inv(p.mantissa^op.j)", "inv(p.mantissa)", EVERY_JET),
    ("system outputs swapped", "src/problems/trace.jl", "Tuple(number[i] for i in results)", "reverse(Tuple(number[i] for i in results))", EVERY_JET),
    ("sums that differ in a constant merged", "src/problems/trace.jl", "Base.:(==)(a::LinKey, b::LinKey) = a.constant == b.constant && a.terms == b.terms\nBase.hash(a::LinKey, h::UInt) = hash(a.terms, hash(a.constant, h))", "Base.:(==)(a::LinKey, b::LinKey) = a.terms == b.terms\nBase.hash(a::LinKey, h::UInt) = hash(a.terms, h)", EVERY_JET),
    ("powers that differ in the exponent merged", "src/problems/trace.jl", "Base.:(==)(a::PowKey, b::PowKey) = a.a == b.a && a.r == b.r\nBase.hash(a::PowKey, h::UInt) = hash(a.a, hash(a.r, h))", "Base.:(==)(a::PowKey, b::PowKey) = a.a == b.a\nBase.hash(a::PowKey, h::UInt) = hash(a.a, h)", EVERY_JET),
    ("quotient confused with its inverse", "src/problems/trace.jl", "record!(recorder(x, y), Div(a, b))", "record!(recorder(x, y), Div(minmax(a, b)...))", EVERY_JET),
    ("pi and e merged", "src/problems/constants.jl", "hash(a.value, hash(:Literal, h))", "hash(:Literal, h)\nBase.:(==)(a::Literal{Irrational{:π}}, b::Literal{Irrational{:ℯ}}) = true\nBase.:(==)(a::Literal{Irrational{:ℯ}}, b::Literal{Irrational{:π}}) = true", EVERY_JET),
    ("fold: constant+0 loses", "src/problems/constants.jl", "return isexactly(a, 0) ? b : isexactly(b, 0) ? a : Evaluated(+, (a, b))", "return isexactly(a, 0) ? b : a", EVERY_JET),
    ("Newton: last partial step one short", "src/jets/doubling.jl", "while m < goal\n", "while m < goal - 1\n", EVERY_JET),
    ("Newton: last step overruns by one", "src/jets/doubling.jl", "m = n + 1\n    end\n    jets", "m = n + 2\n    end\n    jets", EVERY_JET),
    ("stale weights: Lin constant kept", "src/jets/units.jl", "    b.weights[op.w] = w0\n", "    iszero(b.weights[op.w]) ? (b.weights[op.w] = w0) : (w0 = b.weights[op.w])\n", EVERY_JET),
    ("stale units: first_units keeps max", "src/jets/jet.jl", "        w.bound.units[c] = e\n    end\n    return\nend\nfunction place", "        w.bound.units[c] = max(e, w.bound.units[c])\n    end\n    return\nend\nfunction place", EVERY_JET),
    ("shift by one skips the scaling", "src/series/reparametrise.jl", "    return rescale!(a, α)\nend", "    return isone(β) ? a : rescale!(a, α)\nend", EVERY_SERIES),
    ("rescale zero: constant term lost", "src/series/reparametrise.jl", "b[2:end] .= zero(eltype(b))", "b[1:end] .= zero(eltype(b))", EVERY_SERIES),
    ("rescale zero: tail kept", "src/series/reparametrise.jl", "b[2:end] .= zero(eltype(b))", "nothing", EVERY_SERIES),
    ("affine loops to n-2", "src/series/reparametrise.jl", "for i in 0:(n - 1), j in (n - 1):-1:i", "for i in 0:(n - 1), j in (n - 1):-1:max(i, 1)", EVERY_SERIES),
    ("cos chain sign", "src/problems/trace.jl", "chainsign(::typeof(cos)) = -1", "chainsign(::typeof(cos)) = 1", EVERY_JET),
    ("tanh partner sign", "src/problems/trace.jl", "materialise(1 - node(rec, i)^2), tanh", "materialise(1 + node(rec, i)^2), tanh", EVERY_JET),
    ("pow exponent rounded to Float32", "src/jets/units.jl", "r = b.exponents[op.r]\n", "r = b.exponents[op.r]; b.exponents[op.r] = oftype(r, Float32(r))\n", EVERY_JET),
    ("sqrt odd unit weight", "src/jets/units.jl", "b.weights[op.w] = unit(T, b.units[op.a] - 2e)", "b.weights[op.w] = unit(T, 0)", EVERY_JET),
    ("integ weight unit", "src/jets/units.jl", "branch_sign(op.f, y, x[pad + 1, op.y]) * unit(T, b.units[op.e] - e)", "branch_sign(op.f, y, x[pad + 1, op.y]) * unit(T, 0)", EVERY_JET),
    ("rising: Newton factorial", "src/jets/doubling.jl", "prod((k - D + 2):k)", "prod((k - D + 2):(k - (k > 25)))", EVERY_JET),
    ("result: subnormal branch", "src/jets/jet.jl", "u[k] = shift(x[k], e)", "u[k] = x[k]", EVERY_JET),
    ("result: subnormal branch for Float64", "src/jets/push.jl", "y = shift(x[pad + k, col], e)", "y = x[pad + k, col]", EVERY_JET),
    ("asin: sign of the root on the cut", "src/series/arithmetic.jl", "real(conj(cos(x₀)) * w₀) < 0 ? -1 : 1", "1", ["jets/numeric"]),
    ("asin in Newton: sign of the root on the cut", "src/jets/local.jl", "unit_over(apply(cos, v))", "unit_over(root(square_plus(x.value, -1, 1)))", ["jets/numeric"]),
    ("units may be off by an eighth of the range", "src/jets/jet.jl", "÷ 64)", "÷ 8)", ["jets/numeric"]),
    ("trace compared at the germ only", "src/jets/jet.jl", "    compare_nearby!(w, ops, problem, p, v)\n", "", ["jets/failures"]),
    ("opaque function not compared with numbers", "src/jets/doubling.jl", "i <= M - N ||", "true ||", ["jets/failures"]),
    ("Newton loses the sign of zero", "src/jets/doubling.jl", "fill(-zero(T), n + 1)", "fill(zero(T), n + 1)", ["jets/numeric"]),
    ("acos with the wrong constant", "src/jets/local.jl", "one(x) * π / 2 - asin(x)", "one(x) * π - asin(x)", ["jets/numeric"]),
    ("reciprocal of complex constant", "src/problems/constants.jl", "ExactConstant(Complex(x / m, -y / m))", "ExactConstant(Complex(x / m, y / m))", EVERY_JET),
    ("integer power: odd factor", "src/problems/trace.jl", "result === nothing ? base : result * base", "result === nothing ? base : (m > 2 ? result * base : result * x)", EVERY_JET),
    ("reversion constant", "src/series/reparametrise.jl", "        c *= r\n", "        c *= (k == 1 ? r : h[1] * r * r)\n", EVERY_SERIES),
    # On the compiled kernels.
    ('tile: last partial tile of one order skipped', "src/jets/push.jl", '    if base <= M\n        run_reg_tileN_part!', '    if base < M\n        run_reg_tileN_part!', ["jets/compiled"]),
    ('tile: a block of the partial tile missing', "src/jets/push.jl", ':(blocks = (count + 3) >> 2)', ':(blocks = max(1, (count + 2) >> 2))', ["jets/compiled"]),
    ('tile: partial tile stops one order early', "src/jets/push.jl", ':($rr >= count && return nothing)', ':($rr >= count - 1 && return nothing)', ["jets/compiled"]),
    ('tile: square loses its middle term', "src/jets/push.jl", 'VecElement(0.5 * $va_sym), VecElement(0.0)))', 'VecElement(0.0), VecElement(0.0)))', ["jets/compiled"]),
    ('tile: earlier orders of a square summed from one too late', "src/jets/push.jl", '                p = nohoist(pa)\n                ak = unsafe_load(p, kp + 1)', '                kp == base - 1 && kp > kp_lo + $(2 * NBLK) && continue\n                p = nohoist(pa)\n                ak = unsafe_load(p, kp + 1)', ["jets/compiled"]),
    ('stale history slot', "src/jets/push.jl", 'reg_vals[(node, jj)] for jj in j_start', 'reg_vals[(node, jj == 3 ? 2 : jj)] for jj in j_start', ["jets/compiled"]),
    ('buffer: square loses its middle term', "src/jets/push.jl", '    if 2k <= M\n        unsafe_store!(pacc, mac(ak, 0.5 * ak', '    if 2k < M\n        unsafe_store!(pacc, mac(ak, 0.5 * ak', ["jets/compiled"]),
    ('buffer: last of a short tail lost', "src/jets/push.jl", '                unsafe_store!(pacc, mac(ak, unsafe_load(pa, j + 3), unsafe_load(pacc, dst + 2)), dst + 2)\n', '                nothing\n', ["jets/compiled"]),
    ('buffer: sums of the last jet kept', "src/jets/push.jl", 'zero_stmts = [:(zero_acc_col!(acc, stride, $p, M)) for p in plan.push_nodes]', 'zero_stmts = [:(zero_acc_col!(acc, stride, $p, M)) for p in plan.push_nodes[2:end]]', ["jets/compiled"]),
    ('column of a chain factor thought dead', "src/jets/push.jl", '            needs_col[op.e] = true\n', '            needs_col[op.e] = deg[op.e] < INF_DEG\n', ["jets/compiled"]),
    ("column of a power's base thought dead", "src/jets/push.jl", '        elseif op isa Pow\n            needs_col[op.a] = true\n', '        elseif op isa Pow\n', ["jets/compiled"]),
    ('degree of a product too small', "src/jets/push.jl", 'cap_deg(deg[op.a] + deg[op.b])', 'cap_deg(max(deg[op.a] + deg[op.b] - 1, 0))', ["jets/compiled"]),
    ('degree of a square too small', "src/jets/push.jl", 'INF_DEG : cap_deg(2 * deg[op.a])', 'INF_DEG : cap_deg(max(2 * deg[op.a] - 1, 0))', ["jets/compiled"]),
    ('output fused one order too early', "src/jets/push.jl", 'deg[op.args[l]] + 1 for l in eachindex', 'deg[op.args[l]] for l in eachindex', ["jets/compiled"]),
    ('gain fused with the wrong weight', "src/jets/push.jl", 'FusedOut(true, k_fuse, src, op.w + l0, ft)', 'FusedOut(true, k_fuse, src, op.w + 1, ft)', ["jets/compiled"]),
    ('factor 2 of a square folded twice', "src/jets/push.jl", '            if fold_here\n                push!(stmts, :($vi = $hk))', '            if false\n                push!(stmts, :($vi = $hk))', ["jets/compiled"]),
    ('leaf: factor 2 forgotten in the gain', "src/jets/push.jl", '$fgc = let g = $base_g\n                            g + g', '$fgc = let g = $base_g\n                            g', ["jets/compiled"]),
    ('tile: factor 2 forgotten in the gain', "src/jets/push.jl", '                        let g = $base_g\n                            g + g', '                        let g = $base_g\n                            g', ["jets/compiled"]),
    ('limit of the register tiles moved', "src/jets/push.jl", 'is_reg_push = n_push <= 6 &&', 'is_reg_push = n_push < 6 &&', ["jets/compiled"]),
    ('leaf: last vector of the output one off', "src/jets/push.jl", 'vload4(px_t, order - 2)', 'vload4(px_t, order - 3)', ["jets/compiled"]),
    ('leaf: overflow of the last coefficients unseen', "src/jets/push.jl", '                bad_out = vor4(bad_out, vbitcast_i4(vsub4(vy_o7, vy_o7)))\n', '', ["jets/compiled"]),
    ('output: last vector not checked', "src/jets/push.jl", '        vstore4!(pu, len - 3, vy)\n        bad = vor4(bad, vbitcast_i4(vsub4(vy, vy)))\n', '        vstore4!(pu, len - 3, vy)\n', ["jets/compiled"]),
    ('placement: units too small accepted', "src/jets/push.jl", '$slack) && return false', '$slack) && false', ["jets/compiled"]),
    ('placement: sign of the scale lost in z', "src/jets/push.jl", '                        $w1s = p.mantissa\n                    else', '                        $w1s = abs(p.mantissa)\n                    else', ["jets/compiled"]),
    ('placement: u′ not brought to the unit of u', "src/jets/push.jl", 't1, ok_s = shift_normal(m1, e1s - eu)', 't1, ok_s = m1, true', ["jets/compiled"]),
    ('placement: sign of a reciprocal', "src/jets/push.jl", '$invs = -$xi', '$invs = $xi', ["jets/compiled"]),
    ('square of degree 4 left out of later tiles', "src/jets/push.jl", 'elseif !is_tile0 && plan.deg[i] >= INF_DEG\n', 'elseif false\n', ["jets/compiled"]),
    ('a literal of Float32 that Julia parses as a product', "src/jets/push.jl", '0x1p-100 < abs(x) < 0x1p100', '0x1.0p-100f0 < abs(x) < 0x1.0p100f0', ["jets/compiled"]),
    ('bounded square cut one order early', "src/jets/push.jl", 'k > 2 * deg_a && return zero(T)', 'k >= 2 * deg_a && return zero(T)', ["jets/compiled"]),
    ('bounded divisor cut one order early', "src/jets/push.jl", 'j_hi = min(k, deg_b)\n        if j_hi == 0', 'j_hi = min(k, max(deg_b - 1, 0))\n        if j_hi == 0', ["jets/compiled"]),
    ("fused operation left to the compiler", "src/series/kernels.jl", "= fma(x, y, s)", "= muladd(x, y, s)", ["jets/compiled"]),
    ("size of a node taken from its unit alone", "src/jets/jet.jl", "max(unit(scalartype(T), w.bound.units[i]), abs(value))", "unit(scalartype(T), w.bound.units[i])", ["jets/compiled"]),
    ("fast path before the trace is checked", "src/jets/jet.jl", "if !isnothing(u) && ws.checked[] &&", "if !isnothing(u) &&", ["jets/compiled"]),
]


def start(copy, project):
    return subprocess.run(
        ["julia", "--threads=2", "--startup-file=no", f"--project={project}", str(copy / "run.jl")],
        capture_output=True, text=True, timeout=600,
    )


def run(item, environment, scratch):
    index, (name, path, old, new, tests) = item
    copy = pathlib.Path(scratch) / str(index)
    copy.mkdir()
    for part in ("src", "test"):
        shutil.copytree(ROOT / part, copy / part)
    shutil.copy(ROOT / "Project.toml", copy)
    target = copy / path
    text = target.read_text()
    if old:
        if text.count(old) != 1:
            return name, f"NOT APPLIED ({text.count(old)} matches)"
        target.write_text(text.replace(old, new))
    entry = copy / "src/PadeTaylor.jl"  # the workload would only cost time here
    entry.write_text(entry.read_text().replace("\nWorkload.run()\n", "\n"))
    program = "using PadeTaylor, Test\n" + "".join(
        f'include("{copy}/test/{t}.jl")\n' for t in ["series/types", "series/numbers", "jets/equations", "jets/weierstrass"]
    ) + "@testset \"all\" begin\n" + "".join(f'include("{copy}/test/{t}.jl")\n' for t in tests) + "end\n"
    (copy / "run.jl").write_text(program)
    project = copy / "environment"  # the given one, with the package at its new path
    project.mkdir()
    shutil.copy(pathlib.Path(environment) / "Project.toml", project)
    manifest = (pathlib.Path(environment) / "Manifest.toml").read_text()
    (project / "Manifest.toml").write_text(re.sub(r'path = ".*"', f'path = "{copy}"', manifest))
    try:
        done = start(copy, project)
    except subprocess.TimeoutExpired:
        return name, "caught: does not terminate"

    if done.returncode == 0:
        return name, "SURVIVED"
    output = done.stdout + done.stderr
    caught = re.findall(r"^(.*?): (?:Test Failed|Error During Test) at .*/test/(.*?):\d+", output, re.M)
    if not caught and "Error During Test" in output:  # thrown while the results were computed
        cause = re.search(r"Got exception outside of a @test\n(?:\s*LoadError: )?(?:TaskFailedException\s*nested task error: )?(.*)", output)
        return name, f"caught by {tests[0]}.jl, " + (cause[1].strip()[:80] if cause else "exception")
    if not caught:
        return name, "BROKEN RUN: " + output.strip()[-300:]
    return name, f"caught by {caught[0][1]}, “{caught[0][0]}”"


if __name__ == "__main__":
    only = sys.argv[2:]
    items = [(i, m) for i, m in enumerate(MUTATIONS) if not only or any(o in m[0] for o in only)]
    with tempfile.TemporaryDirectory() as scratch, concurrent.futures.ThreadPoolExecutor(12) as pool:
        for name, outcome in pool.map(lambda item: run(item, sys.argv[1], scratch), items):
            print(f"{name:48s} {outcome}", flush=True)
