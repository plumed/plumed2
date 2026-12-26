#!/usr/bin/env python3
"""Summary of the last regtest run, as JSON.

    regtest/scripts/summary.py                 # every test of regtest/ that has a report
    regtest/scripts/summary.py -o summary.json regtest/basic/rt0 ...

For each test that has a report.txt it gives the status (ok, failure, not_applicable,
deferred), the reason when the test did not run, and, for a failure, the end of the
report with the differences from the references. Tests without a report.txt are only
counted (not_run). `make -C regtest` writes regtest/summary.json with this script.
"""

import argparse
import json
import re
import sys
from pathlib import Path

REGTEST = Path(__file__).resolve().parent.parent
MAX_LINES = 60


def test_status(test):
    """Status of one test from its report.txt, or None if it did not run.

    The status is decided as scripts/check decides it, so that the two summaries
    give the same counts. A test skipped on the CI with PLUMED_ALLOW_SKIP_ON_CI
    counts as ok there: it is ok here too, with the reason.
    """
    report = Path(test) / "report.txt"
    if not report.is_file():
        return None
    text = report.read_text(errors="replace")
    lines = text.splitlines()
    result = {"test": str(Path(test).resolve().relative_to(REGTEST))}
    m = re.search(r"NOT_APPLICABLE \((.*)\)", text)
    if "NOT_APPLICABLE" in text:
        result.update(status="not_applicable", reason=m.group(1) if m else "")
    elif any(line.startswith("DEFERRED (long test") for line in lines):
        result.update(status="deferred", reason="long test")
    elif "FAILURE" in text:
        first = next(i for i, line in enumerate(lines) if "FAILURE" in line)
        details = lines[first:]
        if len(details) > MAX_LINES:
            details = details[:MAX_LINES] + [f"... (see {report})"]
        result.update(status="failure", details="\n".join(details))
    else:
        result["status"] = "ok"
        if "SKIP_ON_CI found!" in lines:
            result["reason"] = "skipped on the CI (PLUMED_ALLOW_SKIP_ON_CI)"
    return result


def count(results, not_run=0):
    """The summary of a list of results (from test_status or alike)."""
    counts = {"ok": 0, "failure": 0, "not_applicable": 0, "deferred": 0}
    for result in results:
        counts[result["status"]] += 1
    counts["not_run"] = not_run
    return {"counts": counts, "tests": results}


def summarize(tests):
    results = [test_status(test) for test in tests]
    done = [r for r in results if r is not None]
    return count(done, len(results) - len(done))


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("tests", nargs="*", help="test directories (default: all)")
    parser.add_argument("-o", "--output", help="write here instead of stdout")
    args = parser.parse_args()
    tests = args.tests or sorted(p.parent for p in REGTEST.glob("*/rt*/Makefile"))
    text = json.dumps(summarize(tests), indent=1) + "\n"
    if args.output:
        Path(args.output).write_text(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
