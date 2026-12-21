#!/usr/bin/env python3
"""Tests of the CI gate of .ci/audit-inputs.py and .ci/audit-keywords.py (no plumed needed).

    python3 .ci/test-audits.py

- check_allowed: more findings fail, fewer give a note, the list is read before it is written
  (also when it is the same file), a partial run gives no notes, writing alone returns 0;
- a plumed that cannot be started stops both audits with exit code 2, instead of a pass.
"""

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
        status == 1 and written == "a.cpp 2\nc.cpp 1\n",
        "the same file is read before it is written",
    )

    status, out = run_check([("CRASH", "d.cpp")], None, allowed)
    with open(allowed) as f:
        written = f.read()
    check(status == 0 and written == "d.cpp 1\n", "writing alone returns 0")

    # plumed that cannot be started: a missing program, and one whose libraries do not load
    broken = os.path.join(tmp, "broken-plumed")
    with open(broken, "w") as f:
        f.write(
            "#!/bin/sh\necho 'error while loading shared libraries' >&2\nexit 127\n"
        )
    os.chmod(broken, 0o755)
    for plumed in (os.path.join(tmp, "missing-plumed"), broken):
        p = subprocess.run(
            [sys.executable, os.path.join(HERE, "audit-inputs.py")]
            + ["--only", "src/colvar/Distance.cpp#0", "--no-variants", "--jobs", "1"]
            + ["--plumed", plumed, "--out", os.path.join(tmp, "out")],
            capture_output=True,
            text=True,
        )
        check(
            p.returncode == 2 and "ERROR: cannot run" in p.stdout,
            f"audit-inputs.py stops when {os.path.basename(plumed)} cannot run",
        )
    root = os.path.dirname(HERE)
    if os.path.exists(os.path.join(root, "json", "syntax.json")):
        p = subprocess.run(
            [sys.executable, os.path.join(HERE, "audit-keywords.py")]
            + ["--only", "^DISTANCE$", "--jobs", "1", "--plumed", broken],
            capture_output=True,
            text=True,
            cwd=root,
        )
        check(
            p.returncode == 2 and "ERROR: cannot run" in p.stdout,
            "audit-keywords.py stops when plumed cannot run",
        )
    else:
        print("skipped audit-keywords.py (json/syntax.json is made by make)")

print(f"{len(failures)} failures")
sys.exit(1 if failures else 0)
