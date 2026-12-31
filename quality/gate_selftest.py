"""Exercise the actual gate from throwaway commits in one detached worktree."""

from pathlib import Path
import re
import subprocess
import tempfile
from time import perf_counter

from gate import ROOT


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


def lean(root, text):
    return append(root, "lean/PadeTaylor/Selftest.lean", "module\n\nimport Mathlib.Data.Set.Basic\n\n" + text)


def selftest():
    cases = (
        ("Julia assertions", "fast", "Julia tests",
         lambda root: append(root, "test/runtests.jl", "\n# oracle: exact\n@test 1 == 2\n"),
         ("Test Failed",)),
        ("Missing oracle", "fast", "Test oracles",
         lambda root: append(root, "test/runtests.jl",
                             '\ntext = """\n# oracle: exact\n"""\nTest.@test true\n'),
         ("needs an oracle comment",)),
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
         lambda root: threshold(root, "julia_suite_seconds", 0), ("(max 0) REGRESSION",)),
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
        ("Benchmark ratio regression", "full", "Benchmarks",
         lambda root: append(root, "benchmarks/cases/gate_failure.jl",
                             'report_benchmark("Gate failure probe", 2.0, 1.0, 1.0)\n'),
         ("A benchmark exceeded its ratio limit",)),
    )
    started = perf_counter()
    failures = 0
    with tempfile.TemporaryDirectory(prefix="gate-selftest-") as work:
        scratch = Path(work) / "checkout"
        git(ROOT, "worktree", "add", "--quiet", "--no-checkout", "--detach", str(scratch), "HEAD")
        try:
            git(scratch, "sparse-checkout", "set", "--no-cone", "/*", "!/archive/")
            baseline = git(scratch, "rev-parse", "HEAD", capture=True).strip()
            for title, mode, check, mutate, evidence in cases:
                git(scratch, "reset", "--quiet", "--hard", baseline)
                changed = mutate(scratch)
                git(scratch, "add", "--", str(changed))
                git(scratch, "-c", "user.name=Gate selftest", "-c", "user.email=gate-selftest@invalid",
                    "-c", "commit.gpgsign=false", "commit", "--quiet", "-m", title)
                completed = subprocess.run(
                    [scratch / "scripts" / "gate", mode], cwd=scratch,
                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, check=False,
                )
                match = re.search(rf"^FAIL {re.escape(check)} \(.*\)$", completed.stdout, re.MULTILINE)
                if completed.returncode and match and all(line in completed.stdout for line in evidence):
                    print(f"PASS selftest {title} → {match[0]}", flush=True)
                else:
                    failures += 1
                    print(f"FAIL selftest {title}, expected FAIL {check}\n{completed.stdout}", flush=True)
        finally:
            git(ROOT, "worktree", "remove", "--force", str(scratch))
    print(f"Selftest {len(cases) - failures}/{len(cases)} passed in {perf_counter() - started:.3f} s")
    return int(failures != 0)
