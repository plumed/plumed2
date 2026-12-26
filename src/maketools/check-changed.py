#!/usr/bin/env python3
"""Check the changes of the current branch: format, build, run the regtests they touch.

Run it from anywhere in a configured source tree:

    src/maketools/check-changed.py              # base: the closest remote master/v2.x
    src/maketools/check-changed.py --base origin/v2.11
    src/maketools/check-changed.py --list       # only show what would run

The changed files are those that differ from the merge base with the base branch,
committed or not, plus untracked files that git does not ignore. Then:

1. C++ files are formatted with the astyle of the repository, python files with ruff.
2. The library (and the native extensions, if any) is rebuilt incrementally.
3. The regtests are selected:
   - tests whose own files changed;
   - tests that use an action or a command-line tool registered in a changed file,
     or in a file that includes a changed header;
   - tests whose config refers to a changed file (e.g. extra_files);
   - every test, when a file of a low-level module (core, tools, ...) or of the
     regtest scripts changed: the whole code depends on them.
4. The selected tests run in parallel. A test that passes leaves nothing behind;
   a failing test keeps tmp/ and report.txt, and its differences are printed.
   All the results are written as JSON (see regtest/scripts/summary.py).

The selection is a heuristic (e.g. it does not follow shortcuts): before asking for a
review, run the whole suite with `make check` or let the CI run.
"""

import argparse
import concurrent.futures
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

# directories of src that astyle does not format (vendored code), as in src/astyle.sh
VENDORED = {"lapack", "blas", "lepton", "asmjit", "xdrfile", "gemmi"}
# modules used by (almost) every action: a change there selects every test
LOW_LEVEL = {
    "config",
    "core",
    "include",
    "lib",
    "main",
    "mpiwrap",
    "setup",
    "small_vector",
    "thread_mpi",
    "tools",
    "wrapper",
}
CXX_SUFFIXES = (".c", ".cpp", ".h", ".inc.in", ".cu", ".cuh")
# files of a test that are not plumed inputs
DATA_SUFFIXES = (
    ".reference",
    ".gz",
    ".xyz",
    ".pdb",
    ".gro",
    ".xtc",
    ".trr",
    ".dcd",
    ".cif",
    ".npy",
    ".h5",
)
REGISTER = re.compile(
    r'PLUMED_REGISTER_(ACTION|CLTOOL)\(\s*[\w:<>]+\s*,\s*"([\w-]+)"\s*\)'
)


def run(cmd, **kwargs):
    return subprocess.run(cmd, check=True, text=True, capture_output=True, **kwargs)


def git(*args):
    return run(["git", *args], cwd=ROOT).stdout


def find_base(base):
    """Merge base with the given branch, or with the closest remote master/v2.x."""
    if base:
        candidates = [base]
    else:
        refs = git("for-each-ref", "--format=%(refname:short)", "refs/remotes").split()
        candidates = [r for r in refs if re.search(r"/(master|v2\.\d+)$", r)]
        if not candidates:
            sys.exit("no remote master or v2.x branch found: give --base")
    best = None
    for ref in candidates:
        merge_base = git("merge-base", ref, "HEAD").strip()
        ahead = int(git("rev-list", "--count", f"{merge_base}..HEAD"))
        if best is None or ahead < best[0]:
            best = (ahead, ref, merge_base)
    ahead, ref, merge_base = best
    print(f"base: {ref} (merge base {merge_base[:10]}, {ahead} commits ahead)")
    return merge_base


def changed_files(merge_base):
    files = git("diff", "--name-only", merge_base).split("\n")
    files += git("ls-files", "--others", "--exclude-standard").split("\n")
    return sorted({f for f in files if f})


def format_cxx(files):
    """Apply the repository astyle to the changed files that src/astyle.sh formats."""
    todo = []
    for f in files:
        parts = Path(f).parts
        if (
            len(parts) == 3
            and parts[0] == "src"
            and parts[1] not in VENDORED
            and f.endswith(CXX_SUFFIXES)
            and (ROOT / f).is_file()
        ):
            todo.append(ROOT / f)
    if not todo:
        return
    astyle = ROOT / "astyle" / "astyle"
    if not astyle.exists():
        run(["make", "-C", str(ROOT / "astyle")])
    for path in todo:
        text = path.read_text()
        with path.open() as stdin:
            new = run(
                [str(astyle), f"--options={ROOT / '.astyle.options'}"], stdin=stdin
            ).stdout
        if new != text:
            path.write_text(new)
            print(f"formatted {path.relative_to(ROOT)}")


def format_python(files):
    todo = [f for f in files if f.endswith(".py") and (ROOT / f).is_file()]
    if not todo:
        return True
    if not shutil.which("ruff"):
        print("ruff not found: python files not formatted or checked")
        return True
    subprocess.run(
        ["ruff", "format", "-q", "--force-exclude", *todo], cwd=ROOT, check=False
    )
    res = subprocess.run(
        ["ruff", "check", "-q", "--force-exclude", "--output-format", "concise", *todo],
        cwd=ROOT,
        check=False,
    )
    return res.returncode == 0


def build(tests, jobs, logdir):
    """Rebuild what the tests need; print the end of the log if make fails."""
    if not (ROOT / "Makefile.conf").exists():
        sys.exit("the tree is not configured: run ./configure first")
    # what make check needs (python does nothing without a python interface)
    targets = ["lib", "python"]
    dry = subprocess.run(
        ["make", "-n", "native-extensions"], cwd=ROOT, capture_output=True, check=False
    )
    if dry.returncode == 0:
        targets.append("native-extensions")
    # the vim syntax files take a few seconds: only for the tests that read them
    if any("vim2html" in config_text(t) for t in tests):
        targets.append("vim")
    log = logdir / "build.log"
    print(f"building {' '.join(targets)} (log in {log})")
    with log.open("w") as out:
        res = subprocess.run(
            ["make", f"-j{jobs}", *targets],
            cwd=ROOT,
            stdout=out,
            stderr=subprocess.STDOUT,
            check=False,
        )
    if res.returncode != 0:
        print("".join(log.read_text().splitlines(keepends=True)[-40:]))
        sys.exit("build failed")


def registered_names(path):
    try:
        return {name for _, name in REGISTER.findall(path.read_text(errors="ignore"))}
    except OSError:
        return set()


def includers(header):
    """Source files of src that include the given header (one level)."""
    module, name = header.parts[1], header.name
    pattern = re.compile(
        r'#include\s+"(\.\./' + re.escape(module) + "/)?" + re.escape(name) + '"'
    )
    found = []
    for path in (ROOT / "src").glob("*/*"):
        if path.suffix in (".cpp", ".h", ".cu") and path != ROOT / header:
            same_module = path.parent.name == module
            text = path.read_text(errors="ignore")
            for m in pattern.finditer(text):
                if m.group(1) or same_module:
                    found.append(path)
                    break
    return found


def all_tests():
    """Every regtest, found as the regtest Makefiles find them."""
    return sorted(p.parent for p in (ROOT / "regtest").glob("*/rt*/Makefile"))


def config_text(test):
    try:
        return (test / "config").read_text(errors="ignore")
    except OSError:
        return ""


def copied_files(test, changed):
    """The changed files that the config of a test refers to (e.g. extra_files)."""
    found = []
    for token in set(re.findall(r"[^\s\"'=;()]+", config_text(test))):
        if "/" in token:
            path = os.path.normpath(test / token)
            if path in changed:
                found.append(changed[path])
    return found


def test_text(test):
    """The text of the inputs of a test (not the references and trajectories)."""
    chunks = []
    for path in test.iterdir():
        if (
            path.is_file()
            and not path.name.endswith(DATA_SUFFIXES)
            and path.stat().st_size < 1_000_000
        ):
            chunks.append(path.read_text(errors="ignore"))
    return "\n".join(chunks)


def select_tests(files):
    """Map the changed files to regtests. Returns ({test: reason}, reason for all)."""
    tests = all_tests()
    selected = {}
    names = {}  # registered name -> changed file that explains it
    changed = {}  # changed regtest files, by absolute path
    for f in files:
        parts = Path(f).parts
        if parts[0] == "regtest" and len(parts) > 2:
            if parts[1] == "scripts":
                return selected, f"{f} changed"
            changed[os.path.normpath(ROOT / f)] = f
            test = ROOT / "regtest" / parts[1] / parts[2]
            if parts[2].startswith("rt") and (test / "Makefile").exists():
                selected[test] = f"{f} changed"
        elif parts[0] == "src" and len(parts) == 3:
            module = parts[1]
            if module in LOW_LEVEL:
                return selected, f"{f} is in a low-level module"
            path = ROOT / f
            found = registered_names(path)
            if not found and path.suffix in (".h", ".cpp", ".inc.in"):
                for user in includers(Path(f)):
                    found |= registered_names(user)
            for name in found:
                names.setdefault(name, f)
            if not found and (ROOT / "regtest" / module).is_dir():
                for test in tests:
                    if test.parent.name == module:
                        selected.setdefault(test, f"{f} changed, no action found")
    if names or changed:
        words = re.compile(r"\b(" + "|".join(map(re.escape, sorted(names))) + r")\b")
        for test in tests:
            if test in selected:
                continue
            copied = copied_files(test, changed)
            if copied:
                selected[test] = f"copies {copied[0]}"
            elif names:
                m = words.search(test_text(test))
                if m:
                    selected[test] = f"uses {m.group(1)} ({names[m.group(1)]})"
    return selected, None


def run_test(test, env, logdir):
    """Run one test. Its result comes only from this run: a missing report or a
    failing make is a failure, and the test keeps tmp/ and report.txt."""
    report = test / "report.txt"
    if report.is_file():
        report.unlink()
    log = logdir / (test.parent.name + "_" + test.name + ".log")
    with log.open("w") as out:
        res = subprocess.run(
            ["make", "-C", str(test), "test"],
            env=env,
            stdout=out,
            stderr=subprocess.STDOUT,
            check=False,
        )
    result = SUMMARY.test_status(test)
    if res.returncode != 0 or result is None:
        tail = "".join(log.read_text(errors="ignore").splitlines(keepends=True)[-20:])
        details = f"make exited with {res.returncode} (log in {log})\n{tail}"
        result = {"test": str(test.relative_to(ROOT / "regtest"))}
        result.update(status="failure", details=details)
    elif result["status"] == "ok":
        report.unlink()  # tmp/ was removed by the test (PLUMED_REGTEST_CLEAN)
    return result


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--base", help="branch the work is based on")
    parser.add_argument("-j", "--jobs", type=int, default=os.cpu_count() or 1)
    parser.add_argument("--list", action="store_true", help="only list the tests")
    parser.add_argument("--all", action="store_true", help="run every test")
    parser.add_argument("--no-format", action="store_true")
    parser.add_argument("--no-build", action="store_true")
    args = parser.parse_args()

    files = changed_files(find_base(args.base))
    if (
        git("config", "--bool", "--default", "false", "core.sparseCheckout").strip()
        == "true"
    ):
        print("sparse checkout: only the tests that are checked out can be selected")
    print(f"{len(files)} changed files")
    selected, everything = select_tests(files)
    if args.all:
        everything = "--all"
    if everything:
        selected = dict.fromkeys(all_tests(), everything)
        print(f"running every test: {everything}")
    for test, reason in sorted(selected.items()):
        if args.list or not everything:
            print(f"  {test.relative_to(ROOT / 'regtest')}: {reason}")
    if not selected:
        print("no regtest uses the changed files")
    if args.list:
        return 0

    ok = True
    if not args.no_format:
        format_cxx(files)
        ok = format_python(files)
    logdir = Path(tempfile.mkdtemp(prefix="plumed-check-changed."))
    if not args.no_build:
        build(sorted(selected), args.jobs, logdir)

    env = dict(os.environ)
    lib = str(ROOT / "src" / "lib")
    plugins = str(ROOT / "_extensions" / "native" / "plumed" / "plugins")
    for var, value in (
        ("LD_LIBRARY_PATH", lib),
        ("PLUMED_PREPEND_PATH", lib),
        ("PLUMED_MODULE_PATH", plugins),
    ):
        env[var] = value + (":" + env[var] if env.get(var) else "")
    env["PLUMED_MAKE"] = "make"

    env["PLUMED_REGTEST_CLEAN"] = "yes"
    skipped = {}
    with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        results = list(pool.map(lambda t: run_test(t, env, logdir), sorted(selected)))
    for result in results:
        if result["status"] == "failure":
            print(f"FAILURE: {result['test']}\n{result['details']}\n")
        elif result["status"] != "ok":
            reason = f"{result['status']}: {result['reason']}"
            skipped[reason] = skipped.get(reason, 0) + 1
    for reason, n in sorted(skipped.items()):
        print(f"{n} tests {reason}")
    summary = SUMMARY.count(results)
    (logdir / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    counts = summary["counts"]
    print(
        "tests: " + ", ".join(f"{n} {s}" for s, n in counts.items() if n),
        f"(summary in {logdir / 'summary.json'})",
    )
    if counts["deferred"]:
        print("long tests run with PLUMED_LONG_TESTS=yes")
    ok = ok and counts["failure"] == 0
    return 0 if ok else 1


ROOT = Path(
    subprocess.run(
        ["git", "rev-parse", "--show-toplevel"],
        check=True,
        text=True,
        capture_output=True,
    ).stdout.strip()
)

_spec = importlib.util.spec_from_file_location(
    "summary", ROOT / "regtest" / "scripts" / "summary.py"
)
SUMMARY = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(SUMMARY)

if __name__ == "__main__":
    sys.exit(main())
