"""Normalize the banners and include guards of immediate src module files."""

import argparse
from datetime import date
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
from tempfile import NamedTemporaryFile


SRC = Path(__file__).resolve().parents[1]
SUFFIXES = (".c", ".cpp", ".h", ".inc.in")
BORDER = b"+" * 73
BANNER_START = re.compile(rb"\A/\* +\++[ \t]*\r?\n")
BANNER_END = re.compile(rb"^\++[ \t]+\*/[ \t]*(?:\r?\n|\Z)", re.M)
YEARS = re.compile(
    rb"^[ \t]*Copyright \(c\) (\d{4}(?:[,-]\d{4})?) The plumed team[ \t]*$", re.M
)
NO_GUARD = b"// PLUMED_NO_HEADER_GUARD"
FILE_COPYRIGHT = b"// PLUMED_FILE_COPYRIGHT"
GENERATED = b"// PLUMED_GENERATED"
LGPL = b"""   Copyright (c) %s The plumed team
   (see the PEOPLE file at the root of the distribution for a list of names)

   See http://www.plumed.org for more information.

   This file is part of plumed, version 2.

   plumed is free software: you can redistribute it and/or modify
   it under the terms of the GNU Lesser General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   plumed is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
   Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public License
   along with plumed.  If not, see <http://www.gnu.org/licenses/>.
"""

IDENTIFIER = rb"[a-zA-Z_][a-zA-Z_0-9]*"
IF_NOT_DEFINED = re.compile(
    rb"![ \t]*defined(?:[ \t]*\([ \t]*("
    + IDENTIFIER
    + rb")[ \t]*\)|[ \t]+("
    + IDENTIFIER
    + rb"))"
)
DIRECTIVE = re.compile(rb"[ \t]*#[ \t]*([a-z]+)\b[ \t]*(.*)")
COMMENTS_AND_LITERALS = re.compile(
    rb"(?P<comment>//(?:\\\r?\n|[^\r\n])*|/\*[\s\S]*?\*/)"
    rb'|(?:\b(?:u8|u|U|L)?R"(?P<delimiter>[^\s()\\]{0,16})\([\s\S]*?\)(?P=delimiter)")'
    rb'|"(?:\\[\s\S]|[^"\\\r\n])*"'
    rb"|(?<![\w'])(?:'(?:\\[\s\S]|[^'\\\r\n])*')"
)
SPLICE = re.compile(rb"\\\r?\n")


def mask_comments_and_literals(source):
    """Keep offsets and line breaks. Literals still count as source tokens."""
    return COMMENTS_AND_LITERALS.sub(
        lambda match: re.sub(
            rb"[^\r\n]", b" " if match["comment"] is not None else b"@", match[0]
        ),
        source,
    )


def directives(source):
    """Index significant logical lines and the bounds of conditional blocks."""
    lines = []
    blocks = {}
    stack = []
    start = end = 0
    for physical_line in source.splitlines(keepends=True):
        end += len(physical_line)
        if physical_line.endswith((b"\\\n", b"\\\r\n")):
            continue
        logical = SPLICE.sub(b"", source[start:end]).strip()
        if logical:
            match = DIRECTIVE.fullmatch(logical)
            directive, arg = match.groups() if match else (b"", b"")
            index = len(lines)
            lines.append((start, end, directive, arg))
            if directive in (b"if", b"ifdef", b"ifndef"):
                stack.append((index, False))
            elif directive in (b"else", b"elif", b"elifdef", b"elifndef") and stack:
                stack[-1] = (stack[-1][0], True)
            elif directive == b"endif":
                if not stack:
                    raise ValueError("unmatched #endif")
                opening, has_alternative = stack.pop()
                blocks[opening] = (index, has_alternative)
        start = end
    if stack:
        raise ValueError("unterminated preprocessor conditional")
    return lines, blocks


def guard_macro(directive, arg):
    if directive == b"ifndef" and re.fullmatch(IDENTIFIER, arg):
        return arg
    if directive == b"if" and (match := IF_NOT_DEFINED.fullmatch(arg)):
        return match[1] or match[2]
    return None


def find_guard(lines, blocks, canonical, allow_partial):
    """Find a guard inside feature conditionals and after preprocessor setup."""
    first, last = 0, len(lines) - 1
    while first < last and first in blocks:
        closing, has_alternative = blocks[first]
        old = guard_macro(*lines[first][2:])
        define, value = lines[first + 1][2:]
        guard_like = old and (
            old == canonical or old.upper().endswith((b"_H", b"_H_INCLUDED", b"_H_"))
        )
        matching_define = old and define == b"define" and value.split()[:1] == [old]
        if matching_define and closing == last and not has_alternative:
            return first, closing, old
        if not allow_partial and (guard_like or (matching_define and has_alternative)):
            raise ValueError(f"ambiguous or malformed include guard {old.decode()}")
        if closing == last and not has_alternative:
            first += 1
            last -= 1
        elif all(line[2] for line in lines[first : closing + 1]):
            # AsmJit, for example, configures macros before its real guard.
            first = closing + 1
        else:
            break
    return None


def guard_name(path):
    name = os.fsencode(f"{path.parent.name}_{path.name}")
    return b"__PLUMED_" + re.sub(rb"[^a-zA-Z0-9_]", b"_", name)


def normalize_guard(body, masked, canonical, newline, markers):
    lines, blocks = directives(masked)
    existing = find_guard(lines, blocks, canonical, NO_GUARD in markers)
    if NO_GUARD in markers:
        if existing:
            raise ValueError(
                "remove the include guard from a PLUMED_NO_HEADER_GUARD file"
            )
        return body, None

    if existing:
        first, closing, old = existing
        if old == canonical:
            if any(
                guard_macro(*lines[index][2:]) == canonical
                for index in blocks
                if index != first
            ):
                raise ValueError(f"duplicate include guard {canonical.decode()}")
            return body, None
        token = re.compile(rb"\b" + old + rb"\b")
        start, define_start = lines[first][0], lines[first + 1][0]
        inner_start, end = lines[first + 1][1], lines[closing][0]
        guard_end = lines[closing][1]
        outside = masked[:start] + masked[inner_start:end] + masked[guard_end:]
        if token.search(SPLICE.sub(b"", outside)):
            raise ValueError(
                f"guard macro {old.decode()} is also used in the header body"
            )
        if re.search(rb"\b" + canonical + rb"\b", SPLICE.sub(b"", masked)):
            raise ValueError(
                f"canonical macro {canonical.decode()} is already used in the header body"
            )
        # Replace the actual directive tokens. The matching #endif may name the guard.
        opening = bytearray(body[start:inner_start])
        for offset in (define_start, start):
            stop = inner_start if offset == define_start else define_start
            matches = list(token.finditer(masked, offset, stop))
            if len(matches) != 1:
                raise ValueError(f"cannot safely rename guard macro {old.decode()}")
            match = matches[0]
            opening[match.start() - start : match.end() - start] = canonical
        return (
            body[:start]
            + opening
            + body[inner_start:end]
            + token.sub(canonical, body[end:guard_end])
            + body[guard_end:],
            old,
        )

    # Keep leading comments outside the guard, even when a block comment ends
    # on the same line as the first directive or declaration.
    if re.search(rb"\b" + canonical + rb"\b", SPLICE.sub(b"", masked)):
        raise ValueError(
            f"canonical macro {canonical.decode()} is already used in the header body"
        )
    start = len(body) if not lines else len(masked) - len(masked.lstrip())
    line_start = body.rfind(b"\n", 0, start) + 1
    if not body[line_start:start].strip():
        start = line_start
    prefix = body[:start]
    payload = body[start:]
    if prefix and not prefix.endswith(b"\n"):
        prefix += newline
    if payload.endswith((b"\\", b"\\\n", b"\\\r\n")):
        raise ValueError("source ends with an unterminated line continuation")
    if payload and not payload.endswith(b"\n"):
        payload += newline
    return (
        prefix
        + b"#ifndef "
        + canonical
        + newline
        + b"#define "
        + canonical
        + newline
        + payload
        + b"#endif"
        + (newline if not body or body.endswith(b"\n") else b""),
        None,
    )


def git(*args, optional=False, input=None):
    result = subprocess.run(
        ["git", "-C", str(SRC), *args], input=input, capture_output=True, check=False
    )
    if result.returncode and not optional:
        raise ValueError(
            result.stderr.decode(errors="replace").strip() or "Git command failed"
        )
    return result


def year_range(start, end):
    if start == end:
        return str(start).encode()
    return f"{start}{',' if end == start + 1 else '-'}{end}".encode()


def copyright_banner(path, previous, custom, annual, today):
    if custom is not None:
        if b"*/" in custom:
            raise ValueError("COPYRIGHT contains a block-comment terminator")
        return custom.replace(b"\r\n", b"\n")
    previous = previous.replace(b"\r\n", b"\n")
    existing = YEARS.search(previous)
    if existing:
        years = existing[1]
        if annual:
            start, end = int(years[:4]), int(years[-4:])
            if today > end:
                years = year_range(start, today)
        # Once present, retain the exact notice, including any additional attribution.
        return previous[: existing.start(1)] + years + previous[existing.end(1) :]
    if previous:
        # An existing nonstandard notice may carry separate per-file attribution.
        return previous
    if git("rev-parse", "--verify", "--quiet", "HEAD", optional=True).returncode == 0:
        log = git("log", "--follow", "-M75%", "--format=%aI", "--", str(path))
        start = min((int(line[:4]) for line in log.stdout.splitlines()), default=today)
    else:
        start = today
    return LGPL % year_range(start, max(start, today))


def normalize(path, original, custom, annual=False, today=None):
    newline = b"\r\n" if original.split(b"\n", 1)[0].endswith(b"\r") else b"\n"
    body = original
    previous = b""
    if opening := BANNER_START.match(original):
        terminator = original.find(b"*/", opening.end())
        closing = BANNER_END.search(original, opening.end())
        if not closing or not closing.start() <= terminator < closing.end():
            raise ValueError("unterminated or malformed header banner")
        previous = original[opening.end() : closing.start()]
        body = original[closing.end() :]

    masked = mask_comments_and_literals(body) if path.suffix == ".h" else None
    # File properties are standalone comments in the leading preamble.
    if masked is None:
        preamble = re.match(rb"(?:[ \t\r\n]|//[^\n]*|/\*[\s\S]*?\*/)*", body)[0]
    else:
        preamble = body[: len(masked) - len(masked.lstrip())]
    markers = {
        match[0].strip()
        for match in COMMENTS_AND_LITERALS.finditer(preamble)
        if match[0].startswith(b"//")
    }
    if GENERATED in markers:
        if masked is not None:
            guarded, _ = normalize_guard(
                body, masked, guard_name(path), newline, markers
            )
            if guarded != body:
                raise ValueError(
                    "regenerate this file with its canonical include guard"
                )
        return original, None
    if FILE_COPYRIGHT in markers:
        if not previous:
            raise ValueError("PLUMED_FILE_COPYRIGHT requires a leading per-file notice")
        custom = None
    notice = copyright_banner(
        path, previous, custom, annual, today or date.today().year
    )
    if notice and not notice.endswith(b"\n"):
        notice += b"\n"
    banner = (b"/* " + BORDER + b"\n" + notice + BORDER + b" */\n").replace(
        b"\n", newline
    )
    old = None
    if masked is not None:
        body, old = normalize_guard(body, masked, guard_name(path), newline, markers)
    return banner + body, old


def module_sources(module):
    return sorted(
        path for path in module.iterdir() if is_source(path) and not path.is_symlink()
    )


def is_source(path):
    return path.name.endswith(SUFFIXES) and path.is_file()


def ignored_sources(paths):
    if not paths or git("rev-parse", "--is-inside-work-tree", optional=True).returncode:
        return set()
    # Configured builds put generated files, such as config/version.h, beside
    # the tracked sources. Keep new, unignored files eligible for normalization.
    result = git(
        "check-ignore",
        "--stdin",
        "-z",
        optional=True,
        input=b"".join(os.fsencode(path) + b"\0" for path in paths),
    )
    if result.returncode not in (0, 1):
        raise ValueError(result.stderr.decode(errors="replace").strip())
    return {Path(os.fsdecode(path)) for path in result.stdout.split(b"\0") if path}


def check_guard_names(headers):
    names = {}
    for path in headers:
        name = guard_name(path)
        if name in names:
            raise ValueError(
                f"guard name {name.decode()} collides for {names[name]} and {path}"
            )
        names[name] = path


def check_guard_references(renamed, files):
    if not renamed:
        return
    tokens = re.compile(rb"\b(?:" + b"|".join(renamed) + rb")\b")
    for path in files:
        content = path.read_bytes()
        if tokens.search(SPLICE.sub(b"", content)):
            for match in tokens.finditer(
                SPLICE.sub(b"", mask_comments_and_literals(content))
            ):
                if path != renamed[match[0]]:
                    raise ValueError(
                        f"guard macro {match[0].decode()} is also used in {path}"
                    )


def write_changes(changed):
    written = []
    try:
        for path, (original, normalized) in changed.items():
            if path.read_bytes() != original:
                raise ValueError(f"source changed during normalization: {path}")
            with NamedTemporaryFile(dir=path.parent, delete=False) as output:
                temporary = Path(output.name)
                try:
                    output.write(normalized)
                    output.close()
                    temporary.chmod(path.stat().st_mode)
                    temporary.replace(path)
                    written.append(str(path))
                finally:
                    temporary.unlink(missing_ok=True)
    finally:
        if written:
            git("--literal-pathspecs", "add", "--", *written)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check", action="store_true", help="compare without writing or staging"
    )
    parser.add_argument(
        "--update-years", action="store_true", help="extend PLUMED notices to this year"
    )
    parser.add_argument(
        "--file", action="append", type=Path, help="select a source file (repeatable)"
    )
    parser.add_argument("--plumedcheck", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument(
        "paths", nargs="*", type=Path, help="select modules relative to src"
    )
    args = parser.parse_args(argv)
    if args.check and args.update_years:
        parser.error("--check and --update-years cannot be combined")
    if not args.check and not args.plumedcheck:
        git("rev-parse", "--show-toplevel")
    modules = [
        path
        for path in sorted(SRC.iterdir())
        if path.is_dir() and not path.is_symlink()
    ]
    all_sources = [path for module in modules for path in module_sources(module)]
    ignored = ignored_sources(all_sources)
    all_sources = [path for path in all_sources if path not in ignored]
    if args.plumedcheck or args.file:
        paths = {}
        for filename in args.paths if args.plumedcheck else args.file:
            path = filename.resolve()
            if path in ignored:
                if not args.plumedcheck:
                    parser.error(f"file is ignored by Git: {filename}")
            elif path.parent.parent == SRC and path.name.endswith(SUFFIXES):
                paths[path] = filename
            elif not args.plumedcheck:
                parser.error(f"not a supported module source: {filename}")
    else:
        selected = {((SRC / path).resolve()) for path in args.paths}
        if selected.difference(modules):
            parser.error("expected module directories immediately under src")
        paths = {
            path: path
            for path in all_sources
            if not selected or path.parent in selected
        }
    if any(path.suffix == ".h" for path in paths):
        check_guard_names(path for path in all_sources if path.suffix == ".h")

    custom = {}
    changed = {}
    renamed = {}
    today = date.today().year
    for path, display in paths.items():
        if path.parent not in custom:
            copyright_file = path.parent / "COPYRIGHT"
            custom[path.parent] = (
                copyright_file.read_bytes() if copyright_file.is_file() else None
            )
        try:
            original = path.read_bytes()
            normalized, old = normalize(
                path, original, custom[path.parent], args.update_years, today
            )
            if old:
                if old in renamed:
                    raise ValueError(
                        f"guard macro {old.decode()} is also used in {renamed[old]}"
                    )
                renamed[old] = path
        except (OSError, ValueError) as error:
            raise ValueError(f"{display}: {error}") from error
        if normalized != original:
            changed[path] = (original, normalized)
    check_guard_references(renamed, all_sources)

    if args.check or args.plumedcheck:
        for path in changed:
            fix = f"bash {shlex.quote(str(SRC / 'header.sh'))} --file {shlex.quote(str(path))}"
            print(f"[{paths[path]}:1] (error) :plmd_header: run {fix}", file=sys.stderr)
        return int(bool(changed))

    write_changes(changed)
    print(f"Normalized {len(changed)} of {len(paths)} source files")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError) as error:
        report = (
            "[header.sh:1] (error) :plmd_header:"
            if "--plumedcheck" in sys.argv
            else "header.sh:"
        )
        print(f"{report} {error}", file=sys.stderr)
        sys.exit(2)
