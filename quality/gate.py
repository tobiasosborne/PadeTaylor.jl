"""Run the repository checks and collect the measurements consumed by the ratchet."""

from contextlib import contextmanager
import fcntl
import hashlib
import math
import operator
import os
from pathlib import Path
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
from time import perf_counter
import tomllib

ROOT = Path(__file__).resolve().parents[1]
LEAN = ROOT / "lean"
STATE = ROOT / ".quality"
CACHE = Path(os.environ.get("XDG_CACHE_HOME", Path.home() / ".cache")).resolve() / "pt-quality"
RATCHET = ROOT / "quality" / "ratchet.toml"
CURRENT = "1.13.3"
JULIA_CHECKS = ("Julia tests", "Aqua", "Formatter", "Test oracles", "Export docstrings")
TIMINGS = {"julia_suite_seconds", "gate_fast_seconds"}
REQUIRED_METRICS = {
    "lean_sorry", "lean_nonstandard_axioms", "julia_test_count", "tests_without_oracle",
    "julia_tests_broken", "unreached_test_files", "aqua_failures", "formatter_violations", "exports_without_example",
} | TIMINGS
COMPARISONS = {"max": operator.le, "min": operator.ge, "exact": operator.eq}


def announce(name, passed, elapsed):
    print(f"{'PASS' if passed else 'FAIL'} {name} ({elapsed:.3f} s)", flush=True)


def process(args, *, cwd=ROOT, env=None, capture=False, install=None):
    if not shutil.which(args[0]):
        raise RuntimeError(install or f"Install {args[0]} and put it on PATH.")
    return subprocess.run(
        args, cwd=cwd, env=env, text=True, stdout=subprocess.PIPE if capture else None,
        stderr=subprocess.STDOUT if capture else None, check=False,
    )


def require(result):
    if result.returncode in (-9, 137):
        raise RuntimeError(f"{result.args[0]} was killed. All scripts/cap commands share 30 GB, "
                           "so other jobs may have used it up. Retry when they are done.")
    if result.returncode:
        raise RuntimeError(f"{result.args[0]} exited {result.returncode}. See output above.")
    return result.stdout.strip() if result.stdout else ""


@contextmanager
def locked(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        yield


class Report:
    def __init__(self):
        self.ok = True
        self.metrics = {}
        self.oldest = {}
        self.default_bounds = {}

    def add(self, name, passed, elapsed):
        announce(name, passed, elapsed)
        self.ok &= passed

    def check(self, name, operation):
        started = perf_counter()
        try:
            result = operation()
        except (OSError, RuntimeError, TypeError, ValueError, KeyError) as error:
            print(error, flush=True)
            result = False
        self.add(name, result is not False, perf_counter() - started)
        return result


def cache_digest(paths):
    digest = hashlib.sha256()
    for path in paths:
        digest.update(path.read_bytes())
        digest.update(b"\x00")
    return digest.hexdigest()


@contextmanager
def julia_environment(channel):
    canonical = ROOT / "quality" / "julia"
    versions = f"Manifest-v{'.'.join(channel.split('.')[:2])}.toml"
    manifest = canonical / versions
    if not manifest.exists():
        manifest = canonical / "Manifest.toml"
    project = canonical / "Project.toml"
    key = cache_digest((project, manifest))
    shared = CACHE / "julia" / key
    with locked(shared / "lock"):
        for source in (project, manifest):
            target = shared / source.name
            if not target.exists() or target.read_bytes() != source.read_bytes():
                shutil.copyfile(source, target)
    local = STATE / "julia" / channel / (key + "-" + cache_digest((ROOT / "Project.toml",)))
    # Julia's worktree-local overlay contains the checkout's absolute source path.
    # All registry sources and precompile artifacts live in the shared Julia depot.
    with locked(local / "lock"):
        if not (local / "ready").exists():
            shutil.copyfile(shared / project.name, local / "Project.toml")
            shutil.copyfile(shared / manifest.name, local / "Manifest.toml")
        yield local


def julia_command(channel, environment, bounds="auto"):
    return ["julia", f"+{channel}", "--startup-file=no", "--history-file=no",
            f"--check-bounds={bounds}", f"--project={environment}"]


def julia_checks(report, channel, mode="current"):
    environment_label = {
        "oldest": "Julia oldest environment", "default-bounds": "Julia default-bounds environment",
    }.get(mode, "Julia environment")
    labels = {
        "current": JULIA_CHECKS,
        "oldest": ("Julia oldest tests",),
        "default-bounds": ("Julia default-bounds tests",),
        "benchmarks": ("Benchmarks",),
    }[mode]
    expected = (environment_label, *labels)
    seen = set()
    started = perf_counter()
    print(f"Running Julia +{channel} ({mode})", flush=True)
    try:
        with julia_environment(channel) as environment, tempfile.TemporaryDirectory() as work:
            result_path = Path(work) / "report.tsv"
            result = process(
                [*julia_command(channel, environment, "yes" if mode == "current" else "auto"),
                 ROOT / "quality" / "julia_checks.jl",
                 ROOT, mode, result_path, channel],
                env={**os.environ, "JULIA_LOAD_PATH": "@:@stdlib", "JULIA_PKG_PRECOMPILE_AUTO": "0"},
                install=f"Install Juliaup and run juliaup add {channel}.",
            )
            if result_path.exists():
                for line in result_path.read_text().splitlines():
                    kind, name, *data = line.split("\t")
                    if kind == "check":
                        status, seconds = data
                        report.add(name, status == "PASS", float(seconds))
                        seen.add(name)
                    elif kind == "metric":
                        readings = {"oldest": report.oldest,
                                    "default-bounds": report.default_bounds}.get(mode, report.metrics)
                        readings[name] = float(data[0])
            require(result)
    except (OSError, RuntimeError, ValueError) as error:
        print(f"{error} Verify Julia +{channel} and its tooling environment.", flush=True)
        if set(expected) <= seen:
            report.add(f"Julia +{channel} process", False, perf_counter() - started)
    finally:
        for missing in expected:
            if missing not in seen:
                report.add(missing, False, perf_counter() - started)


def lean_setup():
    return require(process([ROOT / "scripts" / "lean-setup"]))


def lean_guard():
    actual = Path(require(process(["lean", "--print-prefix"], cwd=LEAN, capture=True))).resolve()
    signature = cache_digest((LEAN / "lean-toolchain", actual / "bin" / "lean"))
    shim = LEAN / ".lake" / f"guard-{signature[:16]}"
    with locked(shim / "lock"):
        (shim / "bin").mkdir(exist_ok=True)
        for directory in ("lib", "src", "share", "include"):
            if not (shim / directory).is_symlink():
                (shim / directory).symlink_to(actual / directory)
        for exe in (actual / "bin").iterdir():
            link = shim / "bin" / exe.name
            if not link.is_symlink():
                implementation = ROOT / "quality" / "lean_compiler" if exe.name == "lean" else exe
                link.symlink_to(implementation)
    return {
        **os.environ,
        "LAKE_OVERRIDE_LEAN": "true",
        "LEAN_SYSROOT": str(shim),
        "PT_LEAN_REAL": str(actual),
        "PT_LEAN_WORKSPACE": str(LEAN),
    }


def lean_build():
    result = process(["lake", "build"], cwd=LEAN, env=lean_guard(), capture=True)
    output = result.stdout
    print(output, end="", flush=True)
    require(result)
    return output


def lean_modules():
    stray = [path for path in LEAN.rglob("*.lean")
             if path.relative_to(LEAN).parts[0] not in (".lake", "PadeTaylor", "PadeTaylor.lean")]
    if stray:
        raise ValueError(f"{stray[0]} is outside the library, so it is never built. Move it below lean/PadeTaylor/.")
    sources = [LEAN / "PadeTaylor.lean", *sorted((LEAN / "PadeTaylor").rglob("*.lean"))]
    for path in sources:
        name = path.relative_to(LEAN).with_suffix("")
        if not all(token.isidentifier() for token in name.parts):
            raise ValueError(f"{path} needs identifier components for the proof audit.")
        yield ".".join(name.parts)


def lean_script(name, imports=("Lean",)):
    """Run quality/<name> with every library module imported and return its output."""
    with tempfile.TemporaryDirectory(dir=LEAN / ".lake", prefix="audit-") as work:
        source = Path(work) / "ProofAudit.lean"
        lines = [f"import {module}" for module in (*imports, *lean_modules())]
        source.write_text("\n".join(lines) + "\n" + (ROOT / "quality" / name).read_text())
        result = process(["lake", "env", "lean", str(source)], cwd=LEAN, env=lean_guard(), capture=True)
        print(result.stdout, end="", flush=True)
        require(result)
    return result.stdout


def lean_audit():
    counts = re.findall(r"^LEAN_METRICS (\d+) (\d+)$", lean_script("lean_audit.lean"), re.MULTILINE)
    if len(counts) != 1:
        raise ValueError("Lean proof audit did not return one semantic count. Check its output.")
    return tuple(map(int, counts[0]))


# Comments nest in Lean. Strings, including raw strings, must never be treated
# as commands, nor may the quote in a character literal open one. A raw string has
# no escapes. Quoted segments can spell the same identifiers as bare ones.
LEAN_TOKEN = re.compile(r'/-|--[^\n]*|r(?P<hashes>#*)"[\s\S]*?"(?P=hashes)|'
                        r'"(?:\\[\s\S]|[^"\\])*"|'
                        r"'(?:\\.[^'\n]*|[^'\\\n])'|"
                        r"«[^»]+»|[\w']+|\S")
LEAN_COMMENT = re.compile(r"/-|-/")


def keeps_sorry_warnings():
    enabled = "sorry" not in (LEAN / "lakefile.toml").read_text()
    if not enabled:
        print("lean/lakefile.toml controls admission warnings. Remove the option.", flush=True)
    for module in lean_modules():
        path = LEAN.joinpath(*module.split(".")).with_suffix(".lean")
        source = path.read_text()
        position = 0
        recent = []
        while token := LEAN_TOKEN.search(source, position):
            position = token.end()
            value = token[0]
            if value == "/-":
                depth = 1
                while depth and (delimiter := LEAN_COMMENT.search(source, position)):
                    position = delimiter.end()
                    depth += 1 if delimiter[0] == "/-" else -1
                continue
            if value.startswith("--"):
                continue
            recent = [*recent[-2:], value.removeprefix("«").removesuffix("»")]
            if recent == ["warn", ".", "sorry"]:
                print(f"{path.relative_to(ROOT)} controls warn.sorry. "
                      "Keep admission warnings enabled, including for anonymous examples.", flush=True)
                enabled = False
    return enabled


def lean_replay():
    output = lean_script("lean_replay.lean", imports=("Lean", "Lean.Replay"))
    if len(re.findall(r"^LEAN_REPLAYED [1-9]\d*$", output, re.MULTILINE)) != 1:
        raise ValueError("The kernel replay did not report its declarations. Check its output.")


def lean_checks(report, cache_ready):
    build = report.check("Lean build", lean_build) if cache_ready else False
    if build is False:
        if not cache_ready:
            report.add("Lean build", False, 0)
        print("Lean proof audit needs a successful build in this worktree.", flush=True)
        report.add("Lean sorry audit", False, 0)
        report.add("Lean axiom audit", False, 0)
        return False
    started = perf_counter()
    try:
        warnings_enabled = keeps_sorry_warnings()
        admitted, nonstandard = lean_audit()
    except (OSError, RuntimeError, ValueError, TypeError) as error:
        print(error, flush=True)
        report.add("Lean sorry audit", False, perf_counter() - started)
        report.add("Lean axiom audit", False, 0)
        return True
    # Lean also warns for an admitted anonymous example, which has no persisted constant.
    warnings = len(set(re.findall(
        r"^warning: .*: declaration uses (?:`sorry`|'sorry')$", build, re.MULTILINE,
    )))
    count = max(admitted, warnings)
    report.metrics["lean_sorry"] = count
    report.metrics["lean_nonstandard_axioms"] = nonstandard
    report.add("Lean sorry audit", count == 0 and warnings_enabled, perf_counter() - started)
    report.add("Lean axiom audit", nonstandard == 0, 0)
    return True


def read_ratchet():
    config = tomllib.loads(RATCHET.read_text())
    metrics = config.get("metrics", {})
    missing = REQUIRED_METRICS - metrics.keys()
    if missing:
        raise ValueError(f"Missing tracked metrics {', '.join(sorted(missing))}. Restore their tables.")
    for name, metadata in metrics.items():
        value = metadata.get("value")
        if type(value) not in (int, float) or not math.isfinite(value) or value < 0:
            raise ValueError(f"{name} needs a finite nonnegative threshold.")
        if metadata.get("direction") not in COMPARISONS:
            raise ValueError(f"{name} needs a max, min or exact direction.")
        if name.startswith("benchmark_") and metadata["direction"] != "max":
            raise ValueError(f"{name} must be a maximum ratio.")
        for field in ("measure", "unit"):
            if not isinstance(metadata.get(field), str) or not metadata[field].strip():
                raise ValueError(f"{name} is missing {field} metadata.")
    return config


def baseline_ref():
    """The branch the ratchet is compared with, main unless PT_RATCHET_BASE names another."""
    named = os.environ.get("PT_RATCHET_BASE")
    for ref in (named,) if named else ("main", "origin/main"):
        commit = process(["git", "rev-parse", "--verify", "--quiet", f"{ref}^{{commit}}"], capture=True)
        if commit.returncode == 0:
            return ref
    raise ValueError("Fetch the main branch. The ratchet is compared with the one on main.")


def exists_on(ref, path):
    return bool(require(process(["git", "ls-tree", "--name-only", ref, path], capture=True)))


def baseline_ratchet(ref):
    """Read the ratchet on `ref`. Return None if it has none yet."""
    if not exists_on(ref, "quality/ratchet.toml"):
        print(f"{ref} has no ratchet yet, so there is nothing to compare with.", flush=True)
        return None
    return tomllib.loads(require(process(["git", "show", f"{ref}:quality/ratchet.toml"], capture=True)))


def ratchet_history(config):
    """The floor only rises. A looser threshold has to name the new ADR that proves the old one wrong."""
    ref = baseline_ref()
    baseline = baseline_ratchet(ref)
    ok = True
    for name, before in (baseline or {"metrics": {}})["metrics"].items():
        after = config["metrics"].get(name)
        if after and after["direction"] == before["direction"] and (
                COMPARISONS[before["direction"]](after["value"], before["value"])):
            continue
        adr = (after or {}).get("adr")
        if adr and (ROOT / "docs" / "adr" / adr).is_file() and not exists_on(ref, f"docs/adr/{adr}"):
            print(f"{name} is looser than on main, as decided in docs/adr/{adr}.", flush=True)
            continue
        print(f"{name} is removed or looser than on main. Restore it, or set adr to the file name of a new ADR.", flush=True)
        ok = False
    return ok


def ratchet_check(config, readings):
    ok = True
    for name in sorted(readings.keys() - config["metrics"].keys()):
        print(f"{name} is measured but not tracked. Add it to quality/ratchet.toml.", flush=True)
        ok = False
    for name, metadata in config["metrics"].items():
        value, direction, unit = (metadata[key] for key in ("value", "direction", "unit"))
        measured = readings.get(name)
        if measured is None or not math.isfinite(measured):
            print(f"{name} has no valid measurement. Run {metadata['measure']}.", flush=True)
            ok = False
        else:
            passed = COMPARISONS[direction](measured, value)
            # Wall-clock time measures whatever else the machine is doing, so it is
            # reported and never fails the gate.
            advisory = name in TIMINGS
            verdict = "" if passed else " over budget, not enforced" if advisory else " REGRESSION"
            print(f"{name} = {measured:.6g} {unit} ({direction} {value}){verdict}", flush=True)
            ok &= passed or advisory
    return ok


def oldest_julia():
    compat = tomllib.loads((ROOT / "Project.toml").read_text())["compat"]["julia"]
    # The supported range is a caret range beginning at a single version.
    if not re.fullmatch(r"\d+\.\d+(?:\.\d+)?", compat):
        raise ValueError("Update oldest_julia to handle this Julia compat range before changing it.")
    return compat + ".0" if compat.count(".") == 1 else compat


def minimum_test_count(config, readings, name):
    """A second suite run has to execute the tests, even if it exits cleanly."""
    floor = config["metrics"]["julia_test_count"]["value"]
    count = readings.get("julia_test_count", 0)
    print(f"{name} ran {count:g} passing assertions (min {floor})", flush=True)
    return count >= floor


def dependency_compat():
    paths = [ROOT / "Project.toml", ROOT / "quality" / "julia" / "Project.toml"]
    paths.extend((ROOT / "test").glob("Project.toml"))
    paths.extend((ROOT / "lib").glob("*/Project.toml"))
    paths.extend((ROOT / "lib").glob("*/test/Project.toml"))
    ok = True
    for path in paths:
        project = tomllib.loads(path.read_text())
        dependencies = set().union(*(project.get(key, {}) for key in ("deps", "extras", "weakdeps")))
        compat = project.get("compat", {})
        for missing in sorted(name for name in dependencies if not compat.get(name)):
            print(f"{path.relative_to(ROOT)} needs a [compat] entry for {missing}.", flush=True)
            ok = False
    return ok


def run_gate(mode):
    report = Report()
    config = report.check("Ratchet configuration", read_ratchet)
    if config:
        report.check("Ratchet history", lambda: ratchet_history(config))
    else:
        report.add("Ratchet history", False, 0)
    cache_ready = report.check("Lean cache", lean_setup) is not False
    if cache_ready and mode != "lean":
        # The time budget is for a warm gate, so new proofs compile before the timer
        # starts. The timed Lean build below repeats and reports any failure.
        compiling = perf_counter()
        try:
            process(["lake", "build"], cwd=LEAN, env=lean_guard(), capture=True)
        except (OSError, RuntimeError) as error:
            print(error, flush=True)
        print(f"Lean incremental compile {perf_counter() - compiling:.3f} s, outside the warm timer", flush=True)
    started = perf_counter()
    if mode == "lean":
        lean_checks(report, cache_ready)
        for name, measurement in report.metrics.items():
            print(f"{name} = {measurement}")
        return report
    julia_checks(report, CURRENT)
    report.check("Dependency compat", dependency_compat)
    built = lean_checks(report, cache_ready)
    report.metrics["gate_fast_seconds"] = perf_counter() - started
    if mode == "full":
        julia_checks(report, CURRENT, "default-bounds")
        report.check("Julia default-bounds test count", lambda: bool(config) and
                     minimum_test_count(config, report.default_bounds, "Julia default bounds"))
        oldest = report.check("Julia minimum from compat", oldest_julia)
        if oldest:
            julia_checks(report, oldest, "oldest")
            report.check("Julia oldest test count", lambda: bool(config) and
                         minimum_test_count(config, report.oldest, "Julia minimum"))
        else:
            report.add("Julia oldest tests", False, 0)
        channel = os.environ.get("PT_BENCHMARK_JULIA", CURRENT)
        julia_checks(report, channel, "benchmarks")
        if built:
            report.check("Lean kernel replay", lean_replay)
        else:
            report.add("Lean kernel replay", False, 0)
    if config:
        active = {name: data for name, data in config["metrics"].items()
                  if mode == "full" or not name.startswith("benchmark_")}
        report.check("Ratchet", lambda: ratchet_check({"metrics": active}, report.metrics))
    else:
        report.add("Ratchet", False, 0)
    print(f"Gate {mode} elapsed after Lean cache setup {perf_counter() - started:.3f} s", flush=True)
    return report


def tighten(timings):
    with locked(STATE / "ratchet.lock"):
        original = RATCHET.read_text()
        config = read_ratchet()
        reports = [run_gate("full" if index == 0 else "fast") for index in range(5 if timings else 1)]
        if not all(report.ok for report in reports):
            raise ValueError("Ratchet thresholds were not changed. Fix the gate failures and retry.")
        if RATCHET.read_text() != original:
            raise ValueError("The ratchet changed during measurement. Review the change and retry tightening.")
        updated = original
        for name, metadata in config["metrics"].items():
            before = metadata["value"]
            after = reports[0].metrics[name]
            if name in TIMINGS:
                if not timings:
                    continue
                samples = [report.metrics[name] for report in reports]
                after = math.ceil(max(samples) + max(3 * (max(samples) - min(samples)), 0.15 * statistics.median(samples)))
                print(f"{name} warm samples {samples}, threshold proposed {after} s")
            elif name.startswith("benchmark_"):
                # The calibrated samples may understate the ratio under noise.
                # A derived lower bound is the minimum basis for headroom.
                after = min(before, math.ceil(max(1, after) * 1.25 * 100) / 100)
            elif type(before) is int and float(after).is_integer():
                after = int(after)
            if not COMPARISONS[metadata["direction"]](after, before):
                raise ValueError(f"Refusing to loosen {name} from {before} to {after}.")
            table = rf"(\[metrics\.{re.escape(name)}\][^\[]*?^value\s*=\s*)[^\n]+"
            updated, count = re.subn(table, lambda m: m[1] + str(after), updated, count=1, flags=re.MULTILINE)
            if count != 1:
                raise ValueError(f"Could not locate the threshold for {name}. Keep each metric in its named TOML table.")
        if updated != original:
            with tempfile.NamedTemporaryFile(mode="w", dir=RATCHET.parent, delete=False) as staged:
                staged.write(updated)
            os.chmod(staged.name, RATCHET.stat().st_mode & 0o777)
            os.replace(staged.name, RATCHET)
        print("Ratchet thresholds verified.")


def floor():
    lean_setup()
    start = perf_counter()
    with julia_environment(CURRENT) as environment:
        require(process(
            [*julia_command(CURRENT, environment, "yes"), "-e",
             "using Pkg, PadeTaylor, Test, Aqua, Runic, JuliaSyntax, REPL"],
            env={**os.environ, "JULIA_LOAD_PATH": "@:@stdlib"},
        ))
    julia = perf_counter() - start
    start = perf_counter()
    require(process(["lake", "--no-build", "build"], cwd=LEAN, env=lean_guard()))
    lake = perf_counter() - start
    print(f"Floor Julia startup and cache load {julia:.3f} s, Lake no-op {lake:.3f} s, total {julia + lake:.3f} s")


def main():
    args = sys.argv[1:]
    if args in (["fast"], ["full"], ["lean"]):
        return 0 if run_gate(args[0]).ok else 1
    if args in (["tighten"], ["tighten", "--timings"]):
        tighten(timings="--timings" in args)
        return 0
    if args == ["floor"]:
        floor()
        return 0
    if args == ["benchmarks"]:
        report = Report()
        julia_checks(report, os.environ.get("PT_BENCHMARK_JULIA", CURRENT), "benchmarks")
        return int(not report.ok)
    if args[:1] == ["selftest"] and len(args) <= 2:
        from gate_selftest import selftest
        return selftest(*args[1:])
    raise ValueError("Usage: scripts/gate {fast|full|lean|floor|benchmarks|selftest [title pattern]}")


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (RuntimeError, ValueError, OSError, KeyError) as error:
        sys.exit(f"FAIL {error}")
