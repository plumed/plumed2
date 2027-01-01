#!/usr/bin/env python3
"""Ensure the CodeQL report lists every result on the changed lines."""

import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import unittest.mock
from urllib.parse import quote


SCRIPT = Path(__file__).with_name("report-sarif.py")
spec = importlib.util.spec_from_file_location("codeql_report", SCRIPT)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def result(rule, path, line, level=None, message="msg"):
    entry = {
        "ruleId": rule,
        "message": {"text": message},
        "locations": [
            {
                "physicalLocation": {
                    "artifactLocation": {"uri": path},
                    "region": {"startLine": line},
                }
            }
        ],
    }
    if level:
        entry["level"] = level
    return entry


REPORT = {
    "version": "2.1.0",
    "runs": [
        {
            "tool": {
                "driver": {"name": "CodeQL"},
                "extensions": [
                    {
                        "rules": [
                            {
                                "id": "cpp/note-rule",
                                "defaultConfiguration": {"level": "note"},
                            },
                            {"id": "cpp/default-rule"},
                        ]
                    }
                ],
            },
            "results": [
                result("cpp/note-rule", "a.cpp", 2, message="see [x](1) | y"),
                result("cpp/default-rule", "a.cpp", 10),
                result("cpp/error-rule", "b.cpp", 1, level="error"),
                result("cpp/note-rule", "c.cpp", 1),
            ],
        }
    ],
}


def git(cwd, *args):
    subprocess.run(["git", *args], cwd=cwd, check=True, capture_output=True)


class ReportTests(unittest.TestCase):
    def test_levels_from_result_or_rule(self):
        found = module.entries(REPORT, "cpp")
        self.assertEqual(
            [e["level"] for e in found], ["note", "warning", "error", "note"]
        )
        self.assertEqual(found[0]["message"], "see x | y")

    def test_changed_lines(self):
        with tempfile.TemporaryDirectory() as tmp:
            git(tmp, "init", "-q")
            git(tmp, "config", "user.email", "ci@example.com")
            git(tmp, "config", "user.name", "ci")
            (Path(tmp) / "a.cpp").write_text("1\n2\n3\n4\n")
            (Path(tmp) / "gone.cpp").write_text("x\n")
            git(tmp, "add", ".")
            git(tmp, "commit", "-qm", "base")
            (Path(tmp) / "a.cpp").write_text("1\ntwo\n3\n")
            (Path(tmp) / "b.cpp").write_text("new\n")
            (Path(tmp) / "gone.cpp").unlink()
            git(tmp, "add", "-A")
            git(tmp, "commit", "-qm", "change")
            changed = module.changed_lines("HEAD^1", cwd=tmp)
        # a deletion leaves the file listed, without lines
        self.assertEqual(changed, {"a.cpp": {2}, "b.cpp": {1}})

    def test_special_paths_and_bytes(self):
        names = ["with space.cpp", 'quote"tab\t.cpp', "caff\u00e8.cpp", "100%.cpp"]
        with tempfile.TemporaryDirectory() as tmp:
            git(tmp, "init", "-q")
            git(tmp, "config", "user.email", "ci@example.com")
            git(tmp, "config", "user.name", "ci")
            for name in names:
                (Path(tmp) / name).write_text("1\n")
            (Path(tmp) / "latin.cpp").write_bytes(b"1\n")
            git(tmp, "add", ".")
            git(tmp, "commit", "-qm", "base")
            for name in names:
                (Path(tmp) / name).write_text("1\n2\n")
            # not UTF-8, and a line that looks like the header of a file in the diff
            (Path(tmp) / "latin.cpp").write_bytes(b"1\n++ b/x.cpp\ncaff\xe8\n")
            git(tmp, "add", "-A")
            git(tmp, "commit", "-qm", "change")
            changed = module.changed_lines("HEAD^1", cwd=tmp)
        self.assertEqual(changed, {**{n: {2} for n in names}, "latin.cpp": {2, 3}})
        # the paths of SARIF are URIs
        results = [result("r", quote(name), 2) for name in names]
        found = module.entries({"runs": [{"results": results}]}, "cpp")
        self.assertEqual([e["path"] for e in found], names)
        self.assertTrue(all(module.on_changed_lines(e, changed) for e in found))

    def test_report_on_changed_lines(self):
        found = module.entries(REPORT, "cpp")
        changed = {"a.cpp": {2}, "b.cpp": {1}}
        markdown, notes = module.report(found, "cpp", changed)
        self.assertIn(
            "**2 results on the changed lines** (1 error, 0 warning, 1 note)", markdown
        )
        self.assertIn("1 other results in the changed files", markdown)
        self.assertIn("4 results in the whole code", markdown)
        self.assertIn("see x \\| y", markdown)
        self.assertNotIn("c.cpp", markdown.split("<details>")[0])
        self.assertEqual(
            notes,
            [
                "::notice file=a.cpp,line=2,endLine=2,"
                + "title=CodeQL note%3A cpp/note-rule::see x | y",
                "::error file=b.cpp,line=1,endLine=1,"
                + "title=CodeQL error%3A cpp/error-rule::msg",
            ],
        )

    def test_report_without_base(self):
        markdown, notes = module.report(module.entries(REPORT, "cpp"), "cpp")
        self.assertEqual(notes, [])
        self.assertNotIn("changed", markdown)
        self.assertIn("| note | `cpp/note-rule` | 2 |", markdown)

    def test_summary_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            (Path(tmp) / "cpp.sarif").write_text(json.dumps(REPORT))
            summary = Path(tmp) / "summary.md"
            env = {"PATH": "/usr/bin:/bin", "GITHUB_STEP_SUMMARY": str(summary)}
            subprocess.run([sys.executable, str(SCRIPT), tmp], check=True, env=env)
            self.assertIn("## CodeQL (cpp)", summary.read_text())

    def test_special_paths_in_the_summary(self):
        # a pipe, a new line, a backtick and a byte that is not UTF-8
        uris = ["src/a%7Cb.cpp", "src/a%0Ab.cpp", "src/a%60b.cpp", "src/a%FFb.cpp"]
        document = {"runs": [{"results": [result("r", uri, 2) for uri in uris]}]}
        found = module.entries(document, "cpp")
        changed = {e["path"]: {2} for e in found}
        github = {"GITHUB_SERVER_URL": "https://x", "GITHUB_REPOSITORY": "o/r"}
        for env in ({}, {**github, "GITHUB_SHA": "1"}):
            with unittest.mock.patch.dict("os.environ", env):
                markdown, notes = module.report(found, "cpp", changed)
            markdown.encode("utf-8")
            rows = [r for r in markdown.split("\n") if "src/a" in r]
            self.assertEqual(len(rows), len(uris))
            for uri in uris:
                self.assertEqual(sum(f"`{uri}:2`" in row for row in rows), 1)
            self.assertTrue(all(row.count("|") == 5 for row in rows))
        self.assertIn("file=src/a%0Ab.cpp,", "".join(notes))
        with tempfile.TemporaryDirectory() as tmp:
            (Path(tmp) / "cpp.sarif").write_text(json.dumps(document))
            summary = Path(tmp) / "summary.md"
            env = {"PATH": "/usr/bin:/bin", "GITHUB_STEP_SUMMARY": str(summary)}
            subprocess.run([sys.executable, str(SCRIPT), tmp], check=True, env=env)
            self.assertIn("## CodeQL (cpp)", summary.read_text("utf-8"))


if __name__ == "__main__":
    unittest.main()
