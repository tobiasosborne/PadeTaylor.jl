"""Break the implementation of C1 and C2 on purpose and check that the suite notices.

    scripts/cap python3 -I research/evidence/c1c2/mutations.py ENVIRONMENT

ENVIRONMENT is a Julia project with Test, SpecialFunctions and StaticArrays.
Every mutation is one replacement in a copy of `src/`. Only the test files named
with it are run. The copies live in a temporary directory.
"""
import concurrent.futures, pathlib, re, shutil, subprocess, sys, tempfile

ROOT = pathlib.Path(__file__).resolve().parents[3]
SERIES, JETS = "series", "jets"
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
    ("trace is not compared at the germ", "src/jets/jet.jl", "agree(recorded, values[l], magnitude(w, i)) ||", "true ||", ["jets/failures"]),
    ("trace is not repeated", "src/problems/trace.jl", "tape == again ||", "true ||", ["jets/failures"]),
    ("swallowed failure is lost", "src/problems/trace.jl", "    rec.failure === nothing || throw(rec.failure)\n    outputs", "    outputs", ["jets/failures"]),
    ("cancelling subexpressions merged", "src/problems/trace.jl", "fold(*, c, w) for (i, w)", "w for (i, w)", ["jets/exact", "jets/solutions"]),
    ("Newton's Jacobian cut at order 3", "src/jets/doubling.jl", "conv(J[i, j], 1, δ[j], k + 1, k + 1)", "conv(J[i, j], 1, δ[j], k + 1, min(k + 1, 3))", ["jets/solutions"]),
    ("Newton's solution is not checked", "src/jets/doubling.jl", "    check_solution(ws.problem, c, R, y)\n", "", ["jets/failures"]),
    ("tie between branches decided silently", "src/jets/local.jl", "x == y && !settled && throw", "false && throw", ["jets/failures"]),
    ("fixed and movable singularities confused", "src/problems/tape.jl", "return !(op isa Union{Component, Derivative}) &&", "return !(op isa Derivative) &&", ["jets/failures"]),
    ("cost formula off by one", "src/jets/cost.jl", "OperationCount(k, 0, 1, k)", "OperationCount(k, 0, 1, k - 1)", ["jets/workspace"]),
    ("boxed value in the hot loop", "src/jets/jet.jl", "    gains = rates(w, s, outs, p)\n", "    gains = rates(w, s, outs, p)\n    push!(Any[], gains)\n", ["jets/workspace"]),
    ("order and size confused in the walk", "src/problems/tape.jl", "lowest(s::NTuple{2, Int}) = s[2]", "lowest(s::NTuple{2, Int}) = max(s[1], s[2])", ["jets/exact"]),
    ("compiled code differs from the walk", "src/jets/jet.jl", "x[k + D + 1, c] = x[k + 1, outs[c]] *", "x[k + D + 1, c] = (s isa Shape && k == 28 ? nextfloat(x[k + 1, outs[c]]) : x[k + 1, outs[c]]) *", ["jets/workspace"]),
]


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
    done = subprocess.run(
        ["julia", "--threads=2", "--startup-file=no", f"--project={project}", str(copy / "run.jl")],
        capture_output=True, text=True, timeout=900,
    )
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
    with tempfile.TemporaryDirectory() as scratch, concurrent.futures.ThreadPoolExecutor(6) as pool:
        for name, outcome in pool.map(lambda item: run(item, sys.argv[1], scratch), items):
            print(f"{name:48s} {outcome}", flush=True)
