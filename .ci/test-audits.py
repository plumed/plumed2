#!/usr/bin/env python3
"""Tests of the CI gate of .ci/audit-inputs.py and .ci/audit-keywords.py (no plumed needed).

    python3 .ci/test-audits.py

- check_allowed: more findings fail, fewer give a note, the list is read before it is written
  (also when it is the same file) and keeps its comments, a partial run gives no notes, writing
  alone returns 0;
- --only, --static-only and --no-variants make a partial run, which cannot write the list;
- a plumed that cannot be started, or that does not run a valid input (e.g. the runtime loader
  cannot load the kernel), stops both audits with exit code 2, instead of a pass;
- the copy of the data is removed also when an audit stops.
"""

import argparse

import contextlib
import importlib.util
import io
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location(
    "audit_inputs", os.path.join(HERE, "audit-inputs.py")
)
ai = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ai)

failures = []


def check(condition, what):
    print(("ok      " if condition else "FAILED  ") + what)
    if not condition:
        failures.append(what)


def run_check(found, *args, **kwargs):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        status = ai.check_allowed(found, *args, **kwargs)
    return status, out.getvalue()


with tempfile.TemporaryDirectory() as tmp:
    allowed = os.path.join(tmp, "list.allowed")

    def write_list(text):
        with open(allowed, "w") as f:
            f.write(text)

    write_list("# comment\na.cpp 1\nb.cpp 2\n")
    status, out = run_check([("CRASH", "a.cpp"), ("ASSERT", "a.cpp")], allowed)
    check(status == 1 and "NEW: a.cpp has 2" in out, "more findings than allowed fail")

    status, out = run_check([("CRASH", "a.cpp"), ("NOT READ", "b.cpp")], allowed)
    check(status == 0 and "NOTE: b.cpp has 1" in out, "fewer findings give a note")

    status, out = run_check([("TIMEOUT", "c.cpp")], allowed)
    check(status == 0, "TIMEOUT is not counted")

    status, out = run_check([("NOT READ", "b.cpp")], allowed, partial=True)
    check(status == 0 and "NOTE" not in out, "a partial run gives no notes")

    status, out = run_check(
        [("CRASH", "a.cpp"), ("CRASH", "a.cpp"), ("CRASH", "c.cpp")], allowed, allowed
    )
    with open(allowed) as f:
        written = f.read()
    check(
        status == 1 and written == "# comment\na.cpp 2\nc.cpp 1\n",
        "the same file is read before it is written, and keeps its comments",
    )

    status, out = run_check([("CRASH", "d.cpp")], None, allowed)
    with open(allowed) as f:
        written = f.read()
    check(status == 0 and written == "# comment\nd.cpp 1\n", "writing alone returns 0")

    new_list = os.path.join(tmp, "new.allowed")
    run_check([("CRASH", "e.cpp")], allowed, new_list)
    with open(new_list) as f:
        written = f.read()
    check(
        written == "# comment\ne.cpp 1\n", "a new list gets the comments of the old one"
    )

    for options, partial in (
        ({}, False),
        ({"only": "x"}, True),
        ({"static_only": True}, True),
        ({"no_variants": True}, True),
    ):
        args = argparse.Namespace(**dict({"only": ""}, **options))
        check(ai.is_partial(args) == partial, f"partial run with {options}: {partial}")

    p = subprocess.run(
        [sys.executable, os.path.join(HERE, "audit-inputs.py")]
        + ["--no-variants", "--write-allowed", os.path.join(tmp, "x.allowed")],
        capture_output=True,
        text=True,
    )
    check(
        p.returncode == 2 and "needs a full run" in p.stderr,
        "--no-variants cannot write the list",
    )

    def fake_plumed(name, text, rc):
        path = os.path.join(tmp, name)
        with open(path, "w") as f:
            f.write(f"#!/bin/sh\necho '{text}' >&2\nexit {rc}\n")
        os.chmod(path, 0o755)
        return path

    # plumed that cannot be started (a missing program, libraries that do not load), and a
    # runtime that cannot load the kernel, which exits with 1 as an input error would
    broken = fake_plumed("broken-plumed", "error while loading shared libraries", 127)
    no_kernel = fake_plumed(
        "no-kernel-plumed", "+++ An error occurred. Message from dlopen(): ...", 1
    )
    # the copy of the data must not be left in TMPDIR when an audit stops
    scratch = os.path.join(tmp, "scratch")
    os.mkdir(scratch)
    env = dict(os.environ, TMPDIR=scratch)
    for plumed in (os.path.join(tmp, "missing-plumed"), broken, no_kernel):
        p = subprocess.run(
            [sys.executable, os.path.join(HERE, "audit-inputs.py")]
            + ["--only", "src/colvar/Distance.cpp#0", "--no-variants", "--jobs", "1"]
            + ["--plumed", plumed, "--out", os.path.join(tmp, "out")],
            capture_output=True,
            text=True,
            env=env,
        )
        check(
            p.returncode == 2 and "ERROR: " in p.stdout,
            f"audit-inputs.py stops with {os.path.basename(plumed)}",
        )
    root = os.path.dirname(HERE)
    if os.path.exists(os.path.join(root, "json", "syntax.json")):
        for plumed in (broken, no_kernel):
            p = subprocess.run(
                [sys.executable, os.path.join(HERE, "audit-keywords.py")]
                + ["--only", "^DISTANCE$", "--jobs", "1", "--plumed", plumed],
                capture_output=True,
                text=True,
                cwd=root,
                env=env,
            )
            check(
                p.returncode == 2 and "ERROR: " in p.stdout,
                f"audit-keywords.py stops with {os.path.basename(plumed)}",
            )
    else:
        print("skipped audit-keywords.py (json/syntax.json is made by make)")
    check(not os.listdir(scratch), "no copy of the data is left behind")

print(f"{len(failures)} failures")
sys.exit(1 if failures else 0)
