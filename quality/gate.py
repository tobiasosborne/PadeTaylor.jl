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
    "aqua_failures", "formatter_violations", "exports_without_example",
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


def julia_command(channel, environment):
    return ["julia", f"+{channel}", "--startup-file=no", "--history-file=no", f"--project={environment}"]


def julia_checks(report, channel, mode="current"):
    environment_label = "Julia oldest environment" if mode == "oldest" else "Julia environment"
    labels = {
        "current": JULIA_CHECKS,
        "oldest": ("Julia oldest tests",),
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
                [*julia_command(channel, environment), ROOT / "quality" / "julia_checks.jl",
                 ROOT, mode, result_path],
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
                    elif kind == "metric" and mode == "current":
                        report.metrics[name] = float(data[0])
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
    sources = [LEAN / "PadeTaylor.lean", *sorted((LEAN / "PadeTaylor").rglob("*.lean"))]
    for path in sources:
        name = path.relative_to(LEAN).with_suffix("")
        if not all(token.isidentifier() for token in name.parts):
            raise ValueError(f"{path} needs identifier components for the proof audit.")
        yield ".".join(name.parts)


def lean_audit(config):
    with tempfile.TemporaryDirectory(dir=LEAN / ".lake", prefix="audit-") as work:
        source = Path(work) / "ProofAudit.lean"
        imports = ["import Lean", *(f"import {name}" for name in lean_modules())]
        source.write_text("\n".join(imports) + "\n" + (ROOT / "quality" / "lean_audit.lean").read_text())
        env = {
            **lean_guard(),
            "PT_NATIVE_AXIOMS": "\n".join(config.get("lean", {}).get("native_decide_axioms", [])),
        }
        result = process(["lake", "env", "lean", str(source)], cwd=LEAN, env=env, capture=True)
        output = result.stdout
        print(output, end="", flush=True)
        require(result)
    counts = re.findall(r"^LEAN_METRICS (\d+) (\d+)$", output, re.MULTILINE)
    if len(counts) != 1:
        raise ValueError("Lean proof audit did not return one semantic count. Check its output.")
    return tuple(map(int, counts[0]))


def lean_checks(report, config, cache_ready):
    build = report.check("Lean build", lean_build) if cache_ready else False
    if not build:
        if not cache_ready:
            report.add("Lean build", False, 0)
        print("Lean proof audit needs a successful build in this worktree.", flush=True)
        report.add("Lean sorry audit", False, 0)
        report.add("Lean axiom audit", False, 0)
        return
    started = perf_counter()
    try:
        admitted, nonstandard = lean_audit(config)
    except (OSError, RuntimeError, ValueError, TypeError) as error:
        print(error, flush=True)
        report.add("Lean sorry audit", False, perf_counter() - started)
        report.add("Lean axiom audit", False, 0)
        return
    # Lean also warns for an admitted anonymous example, which has no persisted constant.
    warnings = len(set(re.findall(
        r"^warning: .*: declaration uses (?:`sorry`|'sorry')$", build, re.MULTILINE,
    )))
    count = max(admitted, warnings)
    report.metrics["lean_sorry"] = count
    report.metrics["lean_nonstandard_axioms"] = nonstandard
    report.add("Lean sorry audit", count == 0, perf_counter() - started)
    report.add("Lean axiom audit", nonstandard == 0, 0)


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
        for field in ("measure", "unit"):
            if not isinstance(metadata.get(field), str) or not metadata[field].strip():
                raise ValueError(f"{name} is missing {field} metadata.")
    allowed = config.get("lean", {}).get("native_decide_axioms", [])
    if not isinstance(allowed, list) or not all(isinstance(item, str) and item for item in allowed):
        raise ValueError("lean.native_decide_axioms must list exact Lean names.")
    return config


def ratchet_check(config, readings):
    ok = True
    for name, metadata in config["metrics"].items():
        value, direction, unit = (metadata[key] for key in ("value", "direction", "unit"))
        measured = readings.get(name)
        if measured is None or not math.isfinite(measured):
            print(f"{name} has no valid measurement. Run {metadata['measure']}.", flush=True)
            ok = False
        else:
            passed = COMPARISONS[direction](measured, value)
            print(f"{name} = {measured:.6g} {unit} ({direction} {value})"
                  + ("" if passed else " REGRESSION"), flush=True)
            ok &= passed
    return ok


def oldest_julia():
    compat = tomllib.loads((ROOT / "Project.toml").read_text())["compat"]["julia"]
    # The supported range is a caret range beginning at a single version.
    if not re.fullmatch(r"\d+\.\d+(?:\.\d+)?", compat):
        raise ValueError("Update oldest_julia to handle this Julia compat range before changing it.")
    return compat + ".0" if compat.count(".") == 1 else compat


def run_gate(mode):
    report = Report()
    config = report.check("Ratchet configuration", read_ratchet)
    cache_ready = report.check("Lean cache", lean_setup) is not False
    started = perf_counter()
    if mode == "lean":
        lean_checks(report, config or {}, cache_ready)
        for name, measurement in report.metrics.items():
            print(f"{name} = {measurement}")
        return report
    julia_checks(report, CURRENT)
    lean_checks(report, config or {}, cache_ready)
    report.metrics["gate_fast_seconds"] = perf_counter() - started
    if config:
        report.check("Ratchet", lambda: ratchet_check(config, report.metrics))
    else:
        report.add("Ratchet", False, 0)
    if mode == "full":
        oldest = report.check("Julia minimum from compat", oldest_julia)
        if oldest:
            julia_checks(report, oldest, "oldest")
        else:
            report.add("Julia oldest tests", False, 0)
        channel = os.environ.get("PT_BENCHMARK_JULIA", CURRENT)
        julia_checks(report, channel, "benchmarks")
    print(f"Gate {mode} elapsed after Lean cache setup {perf_counter() - started:.3f} s", flush=True)
    return report


def tighten(timings):
    with locked(STATE / "ratchet.lock"):
        original = RATCHET.read_text()
        config = read_ratchet()
        reports = [run_gate("fast") for _ in range(5 if timings else 1)]
        if not all(report.ok for report in reports):
            raise ValueError("Ratchet thresholds were not changed. Fix the gate failures and retry.")
        if RATCHET.read_text() != original:
            raise ValueError("The ratchet changed during measurement. Review the change and retry tightening.")
        updated = original
        for name, metadata in config["metrics"].items():
            before = metadata["value"]
            after = reports[-1].metrics[name]
            if name in TIMINGS:
                if not timings:
                    continue
                samples = [report.metrics[name] for report in reports]
                after = math.ceil(max(samples) + max(3 * (max(samples) - min(samples)), 0.15 * statistics.median(samples)))
                print(f"{name} warm samples {samples}, threshold proposed {after} s")
            elif type(before) is int and after.is_integer():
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
            [*julia_command(CURRENT, environment), "-e", "using Pkg, PadeTaylor, Test, Aqua, Runic, JuliaSyntax, REPL"],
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
    if args == ["selftest"]:
        from gate_selftest import selftest
        return selftest()
    raise ValueError("Usage: scripts/gate {fast|full|lean|selftest|floor}")


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (RuntimeError, ValueError, OSError, KeyError) as error:
        sys.exit(f"FAIL {error}")
