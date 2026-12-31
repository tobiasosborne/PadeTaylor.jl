"""Exercise the actual gate from throwaway commits in detached worktrees."""

from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
from queue import Queue
import re
import shutil
import signal
import subprocess
import tempfile
from time import perf_counter

from gate import ROOT

WORKERS = 1 if os.environ.get("PT_CAP_SERIAL") == "1" else 6
# A gate that hangs is a failure too. A full run takes well under a minute alone.
TIMEOUT = 400

def git(cwd, *args, capture=False):
    return subprocess.run(
        ["git", "-c", "core.hooksPath=/dev/null", "-C", cwd, *args],
        check=True, text=True, stdout=subprocess.PIPE if capture else None,
    ).stdout


def append(root, path, text):
    path = root / path
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a") as out:
        out.write(text)
    return path.relative_to(root)


def replace(root, path, before, after):
    path = root / path
    content = path.read_text()
    if content.count(before) != 1:
        raise ValueError(f"Selftest could not uniquely locate {before!r} in {path.name}")
    path.write_text(content.replace(before, after))
    return path.relative_to(root)


def threshold(root, metric, value):
    path = root / "quality" / "ratchet.toml"
    content, count = re.subn(
        rf"(\[metrics\.{metric}\]\nvalue = )[^\n]+", rf"\g<1>{value}", path.read_text(),
    )
    if count != 1:
        raise ValueError(f"Selftest could not locate ratchet metric {metric}")
    path.write_text(content)
    return path.relative_to(root)


def lean(root, text, name="Selftest", header="module\n\nimport Mathlib.Data.Set.Basic\n\n"):
    return append(root, f"lean/PadeTaylor/{name}.lean", header + text)


def export(root, name, example):
    """Export a documented identity function with the given example block."""
    return replace(root, "src/PadeTaylor.jl", "module PadeTaylor\n",
                   f'module PadeTaylor\n\nexport {name}\n\n"""\n    {name}(x)\n\n{example}\n"""\n{name}(x) = x\n')


def healthy(root):
    """Correct work that looks suspicious. The gate has to accept all of it."""
    lean(root, "/- sorry, and axiom unsound : False -/\n"
         'public def gateWords : String := "sorry axiom native_decide" -- sorry\n')
    # Enough modules to occupy every Lake thread, which an address-space limit cannot serve.
    for index in range(32):
        lean(root, f"public theorem gateMany{index} : {index} = {index} := rfl\n", name=f"Many/M{index}")
    export(root, "gate_identity", "```jldoctest\njulia> gate_identity(1)\n1\n\njulia> [gate_identity(2.5)]\n"
           '1-element Vector{Float64}:\n 2.5\n\njulia> error("no")\nERROR: no\n```')
    lean(root, "/-- Mentions `warn.sorry` in a comment. -/\npublic def gateChar : Char := '\"'\n"
         'public def gateOption : String := "set_option warn.sorry false"\n', name="Words")
    append(root, "lib/Probe/test/runtests.jl", 'using Test\n\ninclude("part.jl")\n')
    append(root, "lib/Probe/test/part.jl", "# oracle: exact\n@test 1 + 1 == 2\n")
    benchmark(root, "collision", COLLISION, '"One addition."; chain = (add = 1,), total = (add = 1,)', limit="4")
    append(root, "test/runtests.jl", '\ninclude("layer/names.jl")\ninclude(joinpath(@__DIR__, "layer", "nested.jl"))\n')
    append(root, "test/layer/names.jl", "check(a, b) = true\nrecord(fields...) = nothing\njulia_files(x) = String[]\n")
    append(root, "test/layer/nested.jl", '# oracle: law\n@testset "nested" begin\n    for i in 1:3\n'
           "        @test i == i\n    end\nend\n")
    return "."


def unmarked_forms(root):
    forms = {
        "plain": "@test 1 == 1\n",
        "loop": "for i in 1:2\n    @test i == i\nend\n",
        "function": "form(x) = @test x == x\nform(1)\n",
        "macro": "macro form(ex)\n    return esc(:(@test $ex))\nend\n@form 1 == 1\n",
        "testset": '@testset "set" begin\n    # oracle: exact\n    @test 1 == 1\nend\n',
        "category": "# oracle: obvious\n@test 1 == 1\n",
        "pinned": "# oracle: pinned\n@test 1 == 1\n",
        "distant": "# oracle: exact\n\n@test 1 == 1\n",
        "tautology": "# oracle: exact\n@test true\n",
    }
    for name, text in forms.items():
        append(root, f"test/forms/{name}.jl", text)
        append(root, "test/runtests.jl", f'\ninclude("forms/{name}.jl")\n')
    return "test"


UNMARKED = tuple(f"test/forms/{place} needs an oracle comment" for place in (
    "plain.jl:1", "loop.jl:2", "function.jl:1", "macro.jl:2", "testset.jl:1", "category.jl:2",
    "pinned.jl:2", "distant.jl:3", "tautology.jl:2",
))


def admission_forms(root):
    forms = {
        "Admit": "public theorem gateAdmit : 1 = 2 := by admit\n",
        "Macro": 'macro "cheat" : tactic => `(tactic| sorry)\npublic theorem gateMacro : 1 = 2 := by cheat\n',
        "Instance": "public instance gateInstance : Inhabited (Fin 0) := ⟨sorry⟩\n",
        "Where": "theorem gateWhere : 1 = 1 := aux.1 where\n  aux : 1 = 1 ∧ 2 = 3 := sorry\n",
        "Def": "def gateDef : Nat := sorry\ntheorem gateUsesDef : gateDef = gateDef := rfl\n",
        "Section": "namespace Inner\nsection\nvariable (n : Nat)\n"
                   "private theorem gateSection : n = 0 := sorry\nend\nend Inner\n",
        "Quiet": "set_option warn.sorry false in\npublic theorem gateQuiet : 1 = 2 := sorry\n",
    }
    for name, text in forms.items():
        lean(root, text, name=f"Forms/{name}")
    # A file outside the module system hides nothing either.
    lean(root, "private theorem gateLegacy : 1 = 2 := sorry\n", name="Forms/Legacy",
         header="import Mathlib.Data.Set.Basic\n")
    return "lean"


ADMISSIONS = tuple(rf"sorryAx is reachable from (?:\S*\.)?{name}\n" for name in (
    "gateAdmit", "gateMacro", "gateInstance", "gateWhere", "gateDef", "gateUsesDef",
    "gateSection", "gateQuiet", "gateLegacy",
))

UNCHECKED = """open Lean Elab Command
set_option debug.skipKernelTC true in
run_cmd liftCoreM <| addDecl <| .thmDecl {
  name := `gateUnchecked, levelParams := [], type := mkConst ``False, value := mkConst ``True.intro }
"""


def skip_oldest(root):
    path = root / "test" / "runtests.jl"
    (root / "test" / "current.jl").write_text(path.read_text())
    path.write_text('VERSION >= v"1.11" && include("current.jl")\n')
    return "test"


def skip_default_bounds(root):
    path = root / "test" / "runtests.jl"
    (root / "test" / "bounds.jl").write_text(path.read_text())
    path.write_text('(Base.JLOptions().check_bounds == 1 || VERSION < v"1.11") && include("bounds.jl")\n')
    return "test"


def benchmark(root, name, kernel, work, limit="1.25"):
    append(root, f"benchmarks/cases/probes/{name}.jl",
           f"struct Probe end\n(::Probe)(x) = {kernel}\nwork = Work({work})\n"
           f'BenchmarkCase("{name}", Probe(), work, 0.5)\n')
    if limit:
        append(root, "quality/ratchet.toml", f'\n[metrics.benchmark_{name}]\nvalue = {limit}\n'
               'direction = "max"\nunit = "ratio"\nmeasure = "scripts/gate full"\n')
    return "."


def slower_horner(root):
    """Do 1.3 times the multiply-adds that the floor counts."""
    replace(root, "benchmarks/cases/numeric/horner.jl", "    return acc\n",
            "    for index in 1:9\n        acc = muladd(x, acc, coefficients[index])\n    end\n    return acc\n")
    return "benchmarks"


# A case that defines the harness's own names must not change any other case.
COLLISION = "x + 1.0e-9\nmeasure(case) = error()\nlatency(op) = 1.0e6\nthroughput(op) = 1.0e6"


def quiet_sorry(root):
    header = "module\n\npublic import Mathlib.Data.Set.Basic\n\n"
    quiet = "set_option warn.«sorry» false in\nexample : 1 = 2 := by sorry\n"
    lean(root, quiet, name="Quiet/Plain", header=header)
    lean(root, "def quote : Char := '\"'\n" + quiet + "def close : Char := '\"'\n", name="Quiet/Char", header=header)
    lean(root, 'def raw : String := r"\\"\n' + quiet + 'def more : String := "x"\n', name="Quiet/Raw", header=header)
    return "lean"


def run_case(scratch, baseline, case):
    title, mode, check, mutate, evidence = case
    git(scratch, "reset", "--quiet", "--hard", baseline)
    git(scratch, "add", "--", str(mutate(scratch)))
    git(scratch, "-c", "user.name=Gate selftest", "-c", "user.email=gate-selftest@invalid",
        "-c", "commit.gpgsign=false", "commit", "--quiet", "-m", title)
    process = subprocess.Popen(
        [scratch / "scripts" / "gate", mode], cwd=scratch, start_new_session=True,
        env={**os.environ, "PT_RATCHET_BASE": baseline},
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
    )
    try:
        output, _ = process.communicate(timeout=TIMEOUT)
    except subprocess.TimeoutExpired:
        os.killpg(process.pid, signal.SIGKILL)
        output, _ = process.communicate()
        return False, f"FAIL selftest {title}, no result after {TIMEOUT} s\n{output}"
    failed = re.findall(r"^FAIL (.*) \(.*\)$", output, re.MULTILINE)
    if check is None:
        good, wanted = process.returncode == 0 and not failed, "a green gate"
    else:
        good, wanted = process.returncode != 0 and check in failed, f"FAIL {check}"
    missing = [line for line in evidence if not (line in output or re.search(line, output))]
    if good and not missing:
        benchmarks = re.findall(r"^\w+ \| .*×.*", output, re.MULTILINE) if title.startswith("Benchmark") else []
        return True, "\n".join([f"PASS selftest {title} → {wanted}", *benchmarks])
    return False, f"FAIL selftest {title}, expected {wanted} and evidence, missing {missing}\n{output}"


def selftest(pattern=""):
    if git(ROOT, "status", "--porcelain", "--", ".", ":!archive", capture=True):
        raise ValueError("The selftest checks HEAD. Commit or remove the local changes first.")
    cases = (
        ("Healthy checkout", "full", None, healthy,
         ("Julia 1.10.0", "PASS Lean kernel replay", "Audited", "6 passing tests", "horner30", "collision")),
        ("Unmarked test forms", "fast", "Test oracles", unmarked_forms, UNMARKED),
        ("Broken test", "fast", "Julia tests",
         lambda root: append(root, "test/runtests.jl", "\n# oracle: exact\n@test_broken 1 == 2\n"),
         ("2 passing tests, 1 broken", "julia_tests_broken = 1")),
        ("Test file never included", "fast", "Test oracles",
         lambda root: append(root, "test/layer/dead.jl", "# oracle: exact\n@test 1 == 2\n"),
         ("test/layer/dead.jl is never run",)),
        ("Formatting outside src", "fast", "Formatter",
         lambda root: append(root, "tools/probe.jl", "f(x)=x+1\n"),
         ("Runic would reformat tools/probe.jl",)),
        ("Signature is not an example", "fast", "Export docstrings",
         lambda root: export(root, "gate_signature", "Example omitted."),
         ("gate_signature needs a docstring with a Julia example",)),
        ("Wrong docstring output", "fast", "Export docstrings",
         lambda root: export(root, "gate_wrong", "```jldoctest\njulia> gate_wrong(1)\n2\n```"),
         ("gate_wrong has a wrong docstring example",)),
        ("Failing docstring example", "fast", "Export docstrings",
         lambda root: export(root, "gate_throws", "```julia\ngate_no_such_name(1)\n```"),
         ("gate_throws has a wrong docstring example", "gate_no_such_name")),
        ("Lean admission forms", "fast", "Lean sorry audit", admission_forms, ADMISSIONS),
        ("Lean file outside the library", "fast", "Lean sorry audit",
         lambda root: append(root, "lean/Stray.lean", "theorem stray : 1 = 2 := sorry\n"),
         ("Stray.lean is outside the library",)),
        ("Lean kernel check skipped", "full", "Lean kernel replay",
         lambda root: lean(root, UNCHECKED, header="module\n\npublic meta import Lean\n\n"),
         ("PASS Lean sorry audit", "PASS Lean axiom audit", "while replaying declaration 'gateUnchecked'")),
        ("Ratchet looser than main", "fast", "Ratchet history",
         lambda root: threshold(root, "gate_fast_seconds", 900),
         ("gate_fast_seconds is removed or looser than on main", "PASS Ratchet (")),
        ("Ratchet loosened by an old decision", "fast", "Ratchet history",
         lambda root: threshold(root, "gate_fast_seconds", '900\nadr = "0001-quality-gate.md"'),
         ("gate_fast_seconds is removed or looser than on main",)),
        ("Tests skipped on the minimum Julia", "full", "Julia oldest test count", skip_oldest,
         ("PASS Julia oldest tests", "Julia minimum ran 0 passing assertions")),
        ("Julia assertions", "fast", "Julia tests",
         lambda root: append(root, "test/runtests.jl", "\n# oracle: exact\n@test 1 == 2\n"),
         ("Test Failed",)),
        ("Missing oracle", "fast", "Test oracles",
         lambda root: append(root, "test/runtests.jl",
                             '\ntext = """\n# oracle: exact\n"""\nTest.@test true\n'),
         ("test/runtests.jl:13 needs an oracle comment",)),
        ("Aqua method ambiguity", "fast", "Aqua",
         lambda root: replace(root, "src/PadeTaylor.jl", "module PadeTaylor\n",
                              "module PadeTaylor\n\ngate_ambiguous(a::Int, b) = a\n"
                              "gate_ambiguous(a, b::Int) = b\n"),
         ("Method ambiguity", "gate_ambiguous")),
        ("Noncanonical Julia formatting", "fast", "Formatter",
         lambda root: append(root, "test/runtests.jl", "\n# oracle: exact\n@test 3+2==5\n"),
         ("Runic would reformat test/runtests.jl",)),
        ("Lean elaboration error", "fast", "Lean build",
         lambda root: lean(root, "def gateTypeError : Nat := True\n"),
         ("error: PadeTaylor/Selftest.lean",)),
        ("Lean sorry", "fast", "Lean sorry audit",
         lambda root: lean(root, "public theorem gateDirectSorry : True := by sorry\n"),
         ("sorryAx is reachable from gateDirectSorry",)),
        ("Lean anonymous sorry", "fast", "Lean sorry audit",
         lambda root: lean(root, "example : True := by sorry\n"),
         ("declaration uses `sorry`",)),
        ("Transitive Lean sorry", "fast", "Lean sorry audit",
         lambda root: lean(root, "private theorem gateHiddenSorry : True := by sorry\n"
                           "public theorem gateTransitivelyAdmitted : True := gateHiddenSorry\n"),
         ("sorryAx is reachable from gateTransitivelyAdmitted",)),
        ("Unused Lean axiom", "fast", "Lean axiom audit",
         lambda root: lean(root, "private axiom gateUnusedAxiom : True\n"),
         ("Non-standard axiom", "gateUnusedAxiom")),
        ("Native decide axiom", "fast", "Lean axiom audit",
         lambda root: lean(root, "theorem gateNative : (1 : Nat) + 1 = 2 := by native_decide\n"),
         ("Non-standard axiom", "native_decide")),
        ("Ratchet max regression", "fast", "Ratchet",
         lambda root: threshold(root, "aqua_failures", -1), ("(max -1) REGRESSION",)),
        ("Ratchet min regression", "fast", "Ratchet",
         lambda root: threshold(root, "julia_test_count", 1000000000), ("(min 1000000000) REGRESSION",)),
        ("Ratchet exact regression", "fast", "Ratchet",
         lambda root: threshold(root, "lean_sorry", 1), ("(exact 1) REGRESSION",)),
        ("Missing export docstring", "fast", "Export docstrings",
         lambda root: replace(root, "src/PadeTaylor.jl", "module PadeTaylor\n",
                              "module PadeTaylor\n\nexport gate_undocumented\ngate_undocumented() = 1\n"),
         ("gate_undocumented needs a docstring",)),
        ("Missing docstring example", "fast", "Export docstrings",
         lambda root: replace(root, "src/PadeTaylor.jl", "module PadeTaylor\n",
                              'module PadeTaylor\n\nexport gate_no_example\n\n"Example omitted."\ngate_no_example() = 1\n'),
         ("gate_no_example needs a docstring with a Julia example",)),
        ("Julia 1.10-only assertion", "full", "Julia oldest tests",
         lambda root: append(root, "test/runtests.jl",
                             '\n# oracle: exact\n@test VERSION != v"1.10.0"\n'),
         ("Running Julia +1.10.0 (oldest)", "PASS Julia tests (")),
        ("Benchmark ratio regression", "full", "Benchmarks", slower_horner,
         ("benchmark_horner30 exceeded its ratchet limit",)),
        ("Benchmark overcounts its floor", "full", "Benchmarks",
         lambda root: benchmark(root, "inflated", "muladd(x, 0.5, 0.25)",
                                '"Claims twice the work."; chain = (fma = 2,), total = (fma = 2,)'),
         ("benchmark_inflated beats its floor",)),
        ("Benchmark overcounts its memory", "full", "Benchmarks",
         lambda root: benchmark(root, "faraway", "x + 1.0e-9",
                                '"Claims a load it does not do."; chain = (add = 1,), total = (add = 1,), '
                                'loads = 1, reach = 2^26', limit="1.0e6"),
         ("benchmark_faraway beats its floor",)),
        ("Benchmark without a limit", "full", "Benchmarks",
         lambda root: benchmark(root, "unlimited", "x + 1.0e-9",
                                '"One addition."; chain = (add = 1,), total = (add = 1,)', limit=None),
         ("Add the maximum for benchmark_unlimited",)),
        ("Benchmark allocates", "full", "Benchmarks",
         lambda root: benchmark(root, "allocating", "x + 0.0 * ncodeunits(string(x))",
                                '"One addition."; chain = (add = 1,), total = (add = 1,)', limit="1.0e6"),
         (r"allocating \| .* \| [1-9]\d* \| true",)),
        ("Library test failure", "fast", "Julia tests",
         lambda root: append(root, "lib/Probe/test/runtests.jl",
                             'using Test\n\n# oracle: exact\n@test 1 == 2\n'),
         ("lib/Probe/test/runtests.jl", "Test Failed")),
        ("Test dependency compat missing", "fast", "Dependency compat",
         lambda root: replace(root, "Project.toml", 'SpecialFunctions = "2"\n', ""),
         ("Project.toml needs a [compat] entry for SpecialFunctions", "FAIL Aqua")),
        ("Inbounds read with forced checks", "full", "Julia tests",
         lambda root: append(root, "test/runtests.jl", "\nfunction gate_inbounds(values)\n"
                             "    @inbounds return values[2]\nend\n\n"
                             "# oracle: exact\n@test gate_inbounds(view([1, 7], 1:1)) == 7\n"),
         ("BoundsError", "PASS Julia default-bounds tests", "PASS Julia oldest tests")),
        ("Tests skipped with default bounds", "full", "Julia default-bounds test count", skip_default_bounds,
         ("PASS Julia default-bounds tests", "Julia default bounds ran 0 passing assertions")),
        ("Suppressed anonymous sorry", "fast", "Lean sorry audit",
         quiet_sorry, tuple(f"lean/PadeTaylor/Quiet/{name}.lean controls warn.sorry" for name in ("Plain", "Char", "Raw"))),
        ("Admission warnings off in Lake", "fast", "Lean sorry audit",
         lambda root: append(root, "lean/lakefile.toml", "\n[leanOptions]\nwarn.sorry = false\n"),
         ("lakefile.toml controls admission warnings",)),
        ("Aliased Test macros", "fast", "Test oracles",
         lambda root: append(root, "test/runtests.jl",
                             '\nimport Test: @test as @t\nconst gate_alias = var"@test"\n@t 2 + 2 == 4\n'),
         ("aliases Test macros", "tests_without_oracle = 2")),
        ("Public unexported name without docs", "fast", "Export docstrings",
         lambda root: replace(root, "src/PadeTaylor.jl", "module PadeTaylor\n",
                              "module PadeTaylor\n\npublic gate_public\n\ngate_public() = 1\n"),
         ("gate_public needs a docstring",)),
    )
    selected = [case for case in cases if re.search(pattern, case[0])]
    if not selected:
        raise ValueError(f"No selftest title matches {pattern!r}.")
    started = perf_counter()
    baseline = git(ROOT, "rev-parse", "HEAD", capture=True).strip()
    idle = Queue()

    def run(case):
        scratch = idle.get()
        try:
            passed, message = run_case(scratch, baseline, case)
        except (OSError, ValueError, subprocess.CalledProcessError) as error:
            passed, message = False, f"FAIL selftest {case[0]}, {error}"
        finally:
            idle.put(scratch)
        print(message, flush=True)
        return passed

    with tempfile.TemporaryDirectory(prefix="gate-selftest-") as work:
        checkouts = [Path(work) / f"checkout-{index}" for index in range(min(WORKERS, len(selected)))]
        try:
            for scratch in checkouts:
                git(ROOT, "worktree", "add", "--quiet", "--no-checkout", "--detach", str(scratch), baseline)
                git(scratch, "sparse-checkout", "set", "--no-cone", "/*", "!/archive/")
                # Lake checks its build products by content hash, so a copy saves
                # recompiling the library in every checkout and hides nothing.
                build = ROOT / "lean" / ".lake" / "build"
                if build.is_dir():
                    shutil.copytree(build, scratch / "lean" / ".lake" / "build", symlinks=True)
                idle.put(scratch)
            with ThreadPoolExecutor(len(checkouts)) as pool:
                passed = sum(pool.map(run, selected))
        finally:
            for scratch in checkouts:
                if scratch.exists():
                    git(ROOT, "worktree", "remove", "--force", str(scratch))
    print(f"Selftest {passed}/{len(selected)} passed in {perf_counter() - started:.3f} s")
    return int(passed != len(selected))
