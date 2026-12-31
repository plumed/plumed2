#!/usr/bin/env python3
"""Input-validation audit: run the examples of the manual, and broken variants of them, and report
the inputs that crash PLUMED instead of stopping with an error message.

Every ```plumed block of src/*/*.{cpp,h}, src/*/module.md and new-manual/**/*.md is an input. Each input is run as
it is, and then once for every variant obtained by changing one keyword of one line:
  - the keyword removed (compulsory keywords must give an error);
  - a number replaced by 0 and by -1;
  - a list of atoms or arguments replaced by its first element.
Each change of a keyword of an action is tried in the first example that has it (--all-variants: in all).
Each run is "plumed driver --parse-only" (--run adds a short trajectory and calculates).

A run is reported when it ends in a way a user should never see:
  CRASH      signal (segmentation fault, abort, FPE...) or a sanitizer report
  ASSERT     plumed_assert / plumed_massert ("+++ assertion failed")
  EXCEPTION  a std exception that is not a PLUMED error (map::at, vector::_M_range_check, stoi...)
  TIMEOUT    the run did not finish
Each run gets at most --max-memory GiB of data and writes files of at most 1 GiB: a variant that asks
for more fails with std::bad_alloc (EXCEPTION) or SIGXFSZ (CRASH) instead of exhausting the machine.
Errors raised with error() or plumed_error() are the expected outcome and are not reported.

Usage (from the root of a compiled source tree, after "source sourceme.sh"):
  python3 .ci/audit-inputs.py [--run] [--jobs N] [--only REGEX] [--no-variants] [--out DIR]
The summary goes to stdout, the inputs and outputs of the reported runs to DIR (default audit/).
"""

import argparse
import concurrent.futures
import contextlib
import glob
import os
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def extract_examples():
    """Return a list of (name, settings, lines) for every ```plumed block."""
    # src/include and src/lib only hold links to the files of the modules
    files = [
        f
        for f in sorted(
            glob.glob(ROOT + "/src/*/*.cpp") + glob.glob(ROOT + "/src/*/*.h")
        )
        if not f.startswith((ROOT + "/src/include/", ROOT + "/src/lib/"))
    ]
    files += sorted(glob.glob(ROOT + "/new-manual/**/*.md", recursive=True))
    files += sorted(glob.glob(ROOT + "/src/*/module.md"))
    examples = []
    for fname in files:
        with open(fname, errors="replace") as f:
            text = f.read()
        if "```plumed" not in text:
            continue
        rel = os.path.relpath(fname, ROOT)
        for n, block in enumerate(re.findall(r"```plumed[^\n]*\n(.*?)```", text, re.S)):
            settings = {}
            lines = []
            for line in block.splitlines():
                if line.lstrip().startswith("#SETTINGS"):
                    for w in line.split()[1:]:
                        if "=" in w:
                            k, v = w.split("=", 1)
                            settings[k] = v
                    continue
                lines.append(line)
            examples.append((f"{rel}#{n}", settings, lines))
    return examples


def skip_reason(settings, lines):
    text = "\n".join(lines)
    if "__FILL__" in text:
        return "exercise with blanks"
    if int(settings.get("NREPLICAS", "1")) > 1:
        return "needs replicas"
    if re.search(r"^\s*LOAD\b", text, re.M):
        return "LOAD"
    return None


KEYVAL = re.compile(r"(\b[A-Za-z_][A-Za-z0-9_]*)=(\{[^}]*\}|[^\s]+)")
NUMBER = re.compile(r"^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$")


ACTION = re.compile(r"^\s*(?:[^\s:]+:\s*)?([A-Za-z_][A-Za-z0-9_]*)")


def variants(lines):
    """Yield (action, description, lines) for every one-keyword change."""
    block = None
    for i, line in enumerate(lines):
        code = line.split("#")[0]
        if "..." in code:
            # first or last line of a multi-line action: the keywords in between belong to it
            if re.match(r"^\s*\.\.\.", code):
                block = None
            else:
                m = ACTION.match(code)
                block = m.group(1) if m else None
            continue
        if not code.strip():
            continue
        m = ACTION.match(code)
        action = block if block else (m.group(1) if m else "")
        for m in KEYVAL.finditer(code):
            key, val = m.group(1), m.group(2)
            if key == "LABEL":
                continue

            def changed(newtoken, what):
                new = code[: m.start()] + newtoken + code[m.end() :]
                return (
                    action,
                    f"line {i + 1}: {what}",
                    lines[:i] + [new] + lines[i + 1 :],
                )

            yield changed("", f"{key} removed")
            if NUMBER.match(val):
                yield changed(f"{key}=0", f"{key}=0")
                yield changed(f"{key}=-1", f"{key}=-1")
            elif "," in val and not val.startswith("{"):
                yield changed(
                    f"{key}={val.split(',')[0]}", f"{key}={val.split(',')[0]}"
                )


SIGNATURES = [
    (
        "CRASH",
        re.compile(
            r"AddressSanitizer|UndefinedBehaviorSanitizer|runtime error:|Segmentation fault|"
            r"Floating point exception"
        ),
    ),
    ("ASSERT", re.compile(r"\+\+\+ assertion failed")),
    (
        "EXCEPTION",
        re.compile(
            r"map::at|_M_range_check|std::out_of_range|std::invalid_argument|\bstoi\b|\bstod\b|"
            r"std::bad_alloc|std::length_error|vector::reserve|basic_string::|"
            r"terminate called|filesystem error"
        ),
    ),
]


LAUNCH_FAILED = "AUDIT: cannot start the run"


class LaunchError(RuntimeError):
    """plumed could not be started: the audit stops instead of reporting no problems."""


def classify(rc, output):
    for kind, pattern in SIGNATURES:
        if pattern.search(output):
            return kind
    if rc < 0 or rc >= 128:
        return "CRASH"
    return None


def make_trajectory(directory, natoms):
    """One frame with natoms atoms on a jittered cubic lattice (no overlapping atoms)."""
    import random

    rnd = random.Random(1)
    side = int(round(natoms ** (1.0 / 3) + 0.5))
    box = side * 0.3
    with open(os.path.join(directory, "traj.xyz"), "w") as f:
        for _ in range(2):
            f.write(f"{natoms}\n{box} {box} {box}\n")
            for n in range(natoms):
                x, y, z = n % side, (n // side) % side, n // side // side
                f.write(
                    "X %.4f %.4f %.4f\n"
                    % tuple(0.3 * c + 0.05 * rnd.random() for c in (x, y, z))
                )


def run_one(lines, settings, args):
    """Run plumed on lines; returns (kind of finding or None, output)."""
    rc, output = launch(lines, settings, args)
    if rc is None:
        return "TIMEOUT", output
    return classify(rc, output), output


def launch(lines, settings, args):
    """Run plumed on lines in a new directory; returns (exit code, or None on timeout, output)."""
    d = tempfile.mkdtemp(prefix="audit")
    try:
        # links to the copy of the data, since some inputs write to the files they mention
        for link in ("regtest", "extras"):
            os.symlink(os.path.join(args.data, link), os.path.join(d, link))
        for f in settings.get("INPUTFILES", "").split(","):
            if f and os.path.exists(os.path.join(args.data, f)):
                dest = os.path.join(d, os.path.basename(f))
                if not os.path.exists(dest):
                    shutil.copy(os.path.join(args.data, f), dest)
        with open(os.path.join(d, "plumed.dat"), "w") as f:
            f.write("\n".join(lines) + "\n")
        cmd = [
            args.plumed,
            "--no-mpi",
            "driver",
            "--plumed",
            "plumed.dat",
            "--kt",
            "2.49",
        ]
        if args.run:
            shutil.copy(args.trajectory, os.path.join(d, "traj.xyz"))
            cmd += ["--ixyz", "traj.xyz"]
        else:
            cmd += ["--parse-only", "--natoms", str(args.natoms)]
        if "MOLFILE" in settings and os.path.exists(
            os.path.join(args.data, settings["MOLFILE"])
        ):
            cmd += ["--pdb", os.path.join(args.data, settings["MOLFILE"])]
        env = dict(os.environ, PLUMED_STACK_TRACE="no", PLUMED_MAXBACKUP="0")
        # A variant (e.g. a size set to -1) can ask for unbounded memory or write without end:
        # limit the data segment and the file size, so that the run fails (std::bad_alloc is
        # an EXCEPTION) instead of exhausting the machine. Each run gets its own session, so
        # nothing it does can signal the audit itself.
        # If the limits cannot be set or plumed cannot be started, the wrapper says so with
        # LAUNCH_FAILED, and the audit stops (LaunchError): it must not pass without running plumed.
        wrapper = (
            f"ulimit -d {args.max_memory * 1024 * 1024} -f {1024 * 1024}"
            f' || {{ echo "{LAUNCH_FAILED} (ulimit)"; exit 125; }}; '
            f'shopt -s execfail; exec "$@"; echo "{LAUNCH_FAILED} ($1)"; exit 125'
        )
        cmd = ["bash", "-c", wrapper, "bash"] + cmd
        try:
            p = subprocess.run(
                cmd,
                cwd=d,
                start_new_session=True,
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=args.timeout,
            )
            output = p.stdout.decode(errors="replace")
            # 126/127: the program or its libraries cannot be loaded (e.g. a missing libplumedKernel)
            if LAUNCH_FAILED in output or p.returncode in (126, 127):
                raise LaunchError(
                    f"cannot run {args.plumed} (exit code {p.returncode}):\n{output.strip()}"
                )
            return p.returncode, output
        except subprocess.TimeoutExpired as e:
            return None, (e.stdout or b"").decode(errors="replace")
    finally:
        shutil.rmtree(d, ignore_errors=True)


@contextlib.contextmanager
def audit_data(args):
    """A copy of regtest/ and new-manual/extras in args.data, removed at the end (also on errors).

    The files the examples read are taken from this copy, which the examples can modify without
    touching the source tree.
    """
    with tempfile.TemporaryDirectory(prefix="auditdata") as args.data:
        shutil.copytree(
            os.path.join(ROOT, "regtest"),
            os.path.join(args.data, "regtest"),
            symlinks=True,
            ignore=shutil.ignore_patterns("tmp"),
        )
        shutil.copytree(
            os.path.join(ROOT, "new-manual", "extras"),
            os.path.join(args.data, "extras"),
        )
        yield


def check_launch(args):
    """Raise LaunchError unless plumed runs a valid input, with the same environment and limits.

    A failure that is not an exit code of the shell, such as a kernel that the runtime loader
    cannot load (plumed exits with 1), would otherwise look like an input that plumed rejects.
    """
    lines = ["d: DISTANCE ATOMS=1,2", "PRINT ARG=d FILE=colvar"]
    rc, output = launch(lines, {}, args)
    if rc != 0:
        raise LaunchError(
            f"{args.plumed} does not run a valid input (exit code {rc}):\n{output.strip()}"
        )


def run_all(pool, run, items):
    """Yield (item, run(item)) as they finish; on LaunchError, cancel the runs not started."""
    futures = {pool.submit(run, item): item for item in items}
    try:
        for fut in concurrent.futures.as_completed(futures):
            yield futures[fut], fut.result()
    except LaunchError:
        pool.shutdown(wait=False, cancel_futures=True)
        raise


# the kinds of findings that --allowed counts; TIMEOUT depends on the machine and is only reported
GATED = {"CRASH", "ASSERT", "EXCEPTION", "NOT READ", "NOT REGISTERED"}


def read_header(path):
    """The comment lines at the top of a list of findings (none if the file does not exist)."""
    header = []
    if os.path.exists(path):
        with open(path) as f:
            for line in f:
                if not line.startswith("#"):
                    break
                header.append(
                    line.rstrip("\n") + "\n"
                )  # the last line can be without newline
    return header


def check_allowed(found, path=None, write=None, partial=False):
    """Compare the number of findings of each source file with the list in path.

    found holds (kind, file) for each finding. path has lines "file n" (# starts a comment),
    as new-manual/broken-examples.allowed. Returns 1 if a file has more findings than allowed,
    so that CI stops on new problems while the old ones are fixed. The list is read before
    write (which may be the same file) gets the current numbers, after the comment lines at the top
    of write (or of path, if write is new). partial (see is_partial) gives no note for the files
    with fewer findings, as they did not run. Without path, the numbers are only written and the return value is 0.
    """
    counts = {}
    for kind, fname in found:
        if kind in GATED:
            counts[fname] = counts.get(fname, 0) + 1
    allowed = {}
    if path:
        with open(path) as f:
            for line in f:
                words = line.split("#")[0].split()
                if len(words) == 2:
                    allowed[words[0]] = int(words[1])
    if write:
        header = read_header(write) or (read_header(path) if path else [])
        with open(write, "w") as f:
            f.writelines(header)
            f.writelines(f"{k} {n}\n" for k, n in sorted(counts.items()))
    if not path:
        return 0
    status = 0
    for fname, n in sorted(counts.items()):
        if n > allowed.get(fname, 0):
            print(f"NEW: {fname} has {n} findings, {allowed.get(fname, 0)} allowed")
            status = 1
    for fname, n in sorted(allowed.items()):
        if counts.get(fname, 0) < n and not partial:
            print(
                f"NOTE: {fname} has {counts.get(fname, 0)} findings, {n} allowed:"
                f" lower its line in {os.path.relpath(path, ROOT)}"
            )
    if status:
        print(f"Fix the new problems. Only if they are expected, update {path} with:")
        for fname, n in sorted(counts.items()):
            print(f"{fname} {n}")
    return status


def is_partial(args):
    """A run that does not look for all the findings of the list: --only, --static-only, --no-variants."""
    return (
        bool(args.only)
        or getattr(args, "static_only", False)
        or getattr(args, "no_variants", False)
    )


def check_allowed_args(parser, args, partial):
    """--write-allowed needs a full run: a partial one would drop the findings it did not look for."""
    if args.write_allowed and partial:
        parser.error(
            "--write-allowed needs a full run (no --only, --static-only or --no-variants)"
        )


def add_max_memory_option(parser):
    """--max-memory, read by run_one (also in audit-keywords.py)."""
    parser.add_argument(
        "--max-memory",
        type=int,
        default=4,
        help="GiB of data segment for each run (the file size limit is 1 GiB)",
    )


def add_allowed_options(parser):
    parser.add_argument(
        "--allowed",
        help="fail only when a file has more findings than this list allows (see check_allowed)",
    )
    parser.add_argument(
        "--write-allowed", help="write the number of findings of each file here"
    )


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--run",
        action="store_true",
        help="calculate on a short trajectory, not only parse",
    )
    parser.add_argument("--jobs", type=int, default=os.cpu_count())
    parser.add_argument(
        "--only", default="", help="regular expression on the example names"
    )
    parser.add_argument(
        "--no-variants", action="store_true", help="run the examples as they are, only"
    )
    parser.add_argument(
        "--all-variants",
        action="store_true",
        help="try a change in every example where it appears, not only in the first one",
    )
    parser.add_argument("--natoms", type=int, default=100000)
    parser.add_argument("--timeout", type=int, default=120)
    add_max_memory_option(parser)
    parser.add_argument("--plumed", default="plumed")
    parser.add_argument("--out", default="audit")
    add_allowed_options(parser)
    args = parser.parse_args()
    partial = is_partial(args)
    check_allowed_args(parser, args, partial)

    examples = [e for e in extract_examples() if re.search(args.only, e[0])]
    runs = []
    seen = set()
    skipped = 0
    for name, settings, lines in examples:
        if skip_reason(settings, lines):
            skipped += 1
            continue
        runs.append((name, "as written", settings, lines))
        if not args.no_variants:
            for action, what, new in variants(lines):
                # the same change of the same keyword of the same action is tried once only
                key = (action, what.split(": ", 1)[1])
                if args.all_variants or key not in seen:
                    seen.add(key)
                    runs.append((name, what, settings, new))
    if args.run:
        os.makedirs(args.out, exist_ok=True)
        args.trajectory = os.path.abspath(os.path.join(args.out, "traj.xyz"))
        make_trajectory(args.out, 3000)
    print(f"{len(examples)} examples ({skipped} skipped), {len(runs)} runs", flush=True)

    found = []
    with audit_data(args), concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        check_launch(args)
        results = run_all(pool, lambda r: run_one(r[3], r[2], args), runs)
        for n, ((name, what, settings, lines), (kind, output)) in enumerate(results):
            if n % 500 == 499:
                print(f"{n + 1} runs done, {len(found)} problems so far", flush=True)
            if kind:
                found.append((kind, name, what, lines, output))

    os.makedirs(args.out, exist_ok=True)
    found.sort(key=lambda x: (x[0], x[1], x[2]))
    for n, (kind, name, what, lines, output) in enumerate(found):
        with open(os.path.join(args.out, f"{n:04d}-{kind}.txt"), "w") as f:
            f.write(
                f"# {kind} {name} ({what})\n"
                + "\n".join(lines)
                + "\n# ---- output\n"
                + output
            )
        message = ""
        for line in output.splitlines():
            if any(p.search(line) for _, p in SIGNATURES):
                message = line.strip()[:200]
                break
        print(f"{kind:9s} {name} ({what}): {message}")
    print(f"{len(found)} problems in {len(runs)} runs; details in {args.out}/")
    if args.allowed or args.write_allowed:
        files = [(kind, name.split("#")[0]) for kind, name, _, _, _ in found]
        return check_allowed(files, args.allowed, args.write_allowed, partial)
    return 1 if found else 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except LaunchError as e:
        print(f"ERROR: {e}")
        sys.exit(2)
