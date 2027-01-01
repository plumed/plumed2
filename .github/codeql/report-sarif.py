#!/usr/bin/env python3
"""Report CodeQL results, notes included, in the job summary and as annotations.

Usage: report-sarif.py SARIF_DIR [BASE]

Code scanning shows a pull request only the new alerts on its diff, and only
when the target branch has an analysis to compare with: pull requests that
target a release or a feature branch get no report, and notes are easy to miss.
This report does not depend on code scanning. With BASE (a git revision, HEAD^1
for the merge commit of a pull request) it lists every result on the lines
changed since BASE, annotating them in the diff, and the other results in the
changed files. It always gives the number of results per rule in the whole code.
It never fails the job: it only reports.
"""

from collections import Counter
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from urllib.parse import quote, unquote

LEVELS = ("error", "warning", "note")
ANNOTATION = {"error": "error", "warning": "warning", "note": "notice"}
# keep the summary well below the 1 MiB GitHub accepts for a step
MAX_ROWS = 200
HUNK = re.compile(r"^@@ -\d+(?:,(\d+))? \+(\d+)(?:,(\d+))? @@")
# a byte in a path quoted by git, as \t or \303
QUOTED = re.compile(rb"\\([0-7]{3}|.)")
ESCAPES = {b"a": b"\a", b"b": b"\b", b"t": b"\t", b"n": b"\n", b"v": b"\v"}
ESCAPES.update({b"f": b"\f", b"r": b"\r"})
# CodeQL links the related locations in the message as [text](index)
LINK = re.compile(r"\[([^\]]*)\]\(\d+\)")
# characters of a path that would break a table, and bytes that are not UTF-8
UNSAFE = re.compile("[\x00-\x1f\x7f`|\udc80-\udcff]")


def diff_path(text):
    """Path of a file from the header of a diff: git quotes the special characters."""
    raw = text.encode("utf-8", "surrogateescape")
    if raw.startswith(b'"'):

        def byte(match):
            code = match.group(1)
            return bytes([int(code, 8)]) if len(code) == 3 else ESCAPES.get(code, code)

        raw = QUOTED.sub(byte, raw[1 : raw.rindex(b'"')])
    elif raw.endswith(b"\t"):
        # added by git after a path with spaces
        raw = raw[:-1]
    return raw.decode("utf-8", "surrogateescape")


def changed_lines(base, cwd=None):
    """Map each file changed since base to the set of its added or modified lines."""
    diff = subprocess.run(
        ["git", "-c", "core.quotePath=false", "diff", "-U0", "--no-color"]
        + ["--src-prefix=a/", "--dst-prefix=b/", "--diff-filter=d", base, "HEAD"],
        cwd=cwd,
        check=True,
        capture_output=True,
        # not all the files are UTF-8
    ).stdout.decode("utf-8", "surrogateescape")
    changed = {}
    lines = None
    content = 0
    for line in diff.split("\n"):
        if content > 0:
            # a removed or added line, that can look like a header
            content -= not line.startswith("\\")
        elif line.startswith("+++ "):
            path = diff_path(line[4:])
            lines = changed.setdefault(path[2:], set()) if path != "/dev/null" else None
        elif lines is not None and (match := HUNK.match(line)):
            start = int(match.group(2))
            removed, count = (1 if n is None else int(n) for n in match.group(1, 3))
            lines.update(range(start, start + count))
            content = removed + count
    return changed


def rule_levels(run):
    """Default level of each rule of the run."""
    tool = run.get("tool", {})
    levels = {}
    for component in [tool.get("driver", {})] + tool.get("extensions", []):
        for rule in component.get("rules", []):
            if "id" in rule:
                level = rule.get("defaultConfiguration", {}).get("level", "warning")
                levels[rule["id"]] = level
    return levels


def entries(document, language):
    """One flat entry per result of a SARIF document."""
    found = []
    for run in document.get("runs", []):
        levels = rule_levels(run)
        for result in run.get("results", []):
            rule = result.get("ruleId", result.get("rule", {}).get("id", "?"))
            level = result.get("level", levels.get(rule, "warning"))
            locations = result.get("locations", [{}])
            location = locations[0].get("physicalLocation", {}) if locations else {}
            region = location.get("region", {})
            start = region.get("startLine", 0)
            message = result.get("message", {}).get("text", "")
            found.append(
                {
                    "language": language,
                    "rule": rule,
                    "level": level if level in LEVELS else "note",
                    "path": unquote(
                        location.get("artifactLocation", {}).get("uri", ""),
                        errors="surrogateescape",
                    ),
                    "start": start,
                    "end": region.get("endLine", start),
                    "message": " ".join(LINK.sub(r"\1", message).split()),
                }
            )
    return found


def on_changed_lines(entry, changed):
    lines = changed.get(entry["path"], ())
    return any(n in lines for n in range(entry["start"], entry["end"] + 1))


def escape(text, property=False):
    """Escape a value of a workflow command."""
    text = text.replace("%", "%25").replace("\r", "%0D").replace("\n", "%0A")
    return text.replace(":", "%3A").replace(",", "%2C") if property else text


def annotation(entry):
    title = escape(f"CodeQL {entry['level']}: {entry['rule']}", True)
    return (
        f"::{ANNOTATION[entry['level']]} file={escape(entry['path'], True)},"
        f"line={entry['start']},endLine={entry['end']},title={title}"
        f"::{escape(entry['message'])}"
    )


def counts(found):
    total = Counter(e["level"] for e in found)
    return ", ".join(f"{total[level]} {level}" for level in LEVELS)


def shown(path):
    """A path as it is written in the summary: the unsafe characters as in a URI."""
    return UNSAFE.sub(lambda m: quote(m.group(), errors="surrogateescape"), path)


def link(entry):
    where = f"{shown(entry['path'])}:{entry['start']}"
    server = os.environ.get("GITHUB_SERVER_URL")
    repository = os.environ.get("GITHUB_REPOSITORY")
    sha = os.environ.get("GITHUB_SHA")
    if not (server and repository and sha):
        return f"`{where}`"
    path = quote(entry["path"], errors="surrogateescape")
    url = f"{server}/{repository}/blob/{sha}/{path}#L{entry['start']}"
    return f"[`{where}`]({url})"


def table(found):
    order = {level: i for i, level in enumerate(LEVELS)}
    found = sorted(found, key=lambda e: (order[e["level"]], e["path"], e["start"]))
    rows = ["| Level | Rule | Location | Message |", "|---|---|---|---|"]
    for e in found[:MAX_ROWS]:
        message = e["message"].replace("|", "\\|")
        rows.append(f"| {e['level']} | `{e['rule']}` | {link(e)} | {message} |")
    if len(found) > MAX_ROWS:
        rows.append(f"\n... and {len(found) - MAX_ROWS} more, see the SARIF artifact")
    return "\n".join(rows)


def per_rule(found):
    total = Counter((e["level"], e["rule"]) for e in found)
    rows = ["| Level | Rule | Results |", "|---|---|---|"]
    order = {level: i for i, level in enumerate(LEVELS)}
    for (level, rule), n in sorted(
        total.items(), key=lambda i: (order[i[0][0]], i[0][1])
    ):
        rows.append(f"| {level} | `{rule}` | {n} |")
    return "\n".join(rows)


def details(summary, body):
    return f"<details><summary>{summary}</summary>\n\n{body}\n\n</details>"


def report(found, language, changed=None):
    """Markdown report and annotations for the results of one language."""
    out = [f"## CodeQL ({language})"]
    notes = []
    if changed is not None:
        diff = [e for e in found if on_changed_lines(e, changed)]
        files = [
            e
            for e in found
            if e["path"] in changed and not on_changed_lines(e, changed)
        ]
        out.append(f"**{len(diff)} results on the changed lines** ({counts(diff)})")
        if diff:
            out.append(table(diff))
        if files:
            out.append(
                details(
                    f"{len(files)} other results in the changed files "
                    f"({counts(files)})",
                    table(files),
                )
            )
        notes = [annotation(e) for e in diff]
    whole = f"{len(found)} results in the whole code ({counts(found)})"
    if not found:
        out.append(whole)
    elif changed is None:
        out += [whole, per_rule(found)]
    else:
        out.append(details(whole, per_rule(found)))
    return "\n\n".join(out) + "\n", notes


def main():
    if len(sys.argv) not in (2, 3):
        raise SystemExit(__doc__)
    directory = Path(sys.argv[1])
    base = sys.argv[2] if len(sys.argv) == 3 and sys.argv[2] else None
    changed = changed_lines(base) if base else None
    summary = os.environ.get("GITHUB_STEP_SUMMARY")
    # the name of a file can have bytes that are not UTF-8
    sys.stdout.reconfigure(errors="surrogateescape")
    for path in sorted(directory.glob("*.sarif")):
        language = path.stem
        found = entries(json.loads(path.read_text()), language)
        markdown, notes = report(found, language, changed)
        # GitHub shows only the first annotations of each kind: all of them
        # are in the summary
        for line in notes:
            print(line)
        if summary:
            with open(summary, "a", encoding="utf-8") as stream:
                stream.write(markdown)
        else:
            print(markdown)


if __name__ == "__main__":
    main()
