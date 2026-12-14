#!/usr/bin/env python3
"""Run isolated regression tests for src/header.sh with Python's stdlib."""

import datetime
import importlib.util
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / "header.sh"
NORMALIZER = Path(__file__).with_name("normalize_headers.py").resolve()
SPEC = importlib.util.spec_from_file_location("normalize_headers", NORMALIZER)
NORMALIZE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(NORMALIZE)
PLUS = "+" * 73
YEAR = datetime.datetime.now().year


def banner(years="2001-2023", opening=73, closing=73):
    return (
        f"/* {'+' * opening}\n"
        f"   Copyright (c) {years} The plumed team\n"
        f"{'+' * closing} */\n"
    )


class HeaderTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="plumed-header-test-")
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.src = self.root / "src"
        self.module = self.src / "example"
        self.module.mkdir(parents=True)
        shutil.copyfile(SCRIPT, self.src / "header.sh")
        (self.src / "maketools").mkdir()
        shutil.copyfile(NORMALIZER, self.src / "maketools" / NORMALIZER.name)
        self.env = dict(
            os.environ,
            GIT_AUTHOR_NAME="Header Test",
            GIT_AUTHOR_EMAIL="header@example.invalid",
            GIT_COMMITTER_NAME="Header Test",
            GIT_COMMITTER_EMAIL="header@example.invalid",
            GIT_AUTHOR_DATE="2012-01-01T12:00:00+0000",
            GIT_COMMITTER_DATE="2012-01-01T12:00:00+0000",
        )
        self.git("init", "-q")

    def git(self, *args):
        return subprocess.check_output(
            [
                "git",
                "-c",
                "commit.gpgsign=false",
                "-c",
                "core.hooksPath=/dev/null",
                *args,
            ],
            cwd=self.root,
            env=self.env,
            stderr=subprocess.STDOUT,
        )

    def run_header(self, *args, success=True, cwd=None):
        result = subprocess.run(
            ["bash", str(self.src / "header.sh"), *(args or ("example",))],
            cwd=cwd or self.src,
            env=self.env,
            capture_output=True,
        )
        self.assertEqual(
            result.returncode == 0, success, (result.stdout + result.stderr).decode()
        )
        return result

    def test_mismatched_borders_preserve_body_and_internal_banners(self):
        body = "int value;\n" + banner() + "int other;\n"
        for opening, closing in [(73, 72), (72, 73), (73, 73)]:
            path = self.module / f"border_{opening}_{closing}.cpp"
            path.write_text(banner(opening=opening, closing=closing) + body)
        self.run_header()
        for path in self.module.glob("*.cpp"):
            text = path.read_text()
            self.assertTrue(text.endswith(body))
            self.assertIn("Copyright (c) 2001-2023 The plumed team", text)
        first = self.git("diff", "--cached", "--binary")
        self.run_header()
        self.assertEqual(first, self.git("diff", "--cached", "--binary"))

    def test_existing_guard_after_marker_is_not_duplicated(self):
        body = (
            "// PLUMED_HEADER_ONLY\n"
            "#ifndef __PLUMED_example_guard_h\n"
            "#define __PLUMED_example_guard_h\n"
            "int value;\n#endif\n"
        )
        path = self.module / "guard.h"
        path.write_text(banner(closing=72) + body)
        self.run_header()
        self.assertTrue(path.read_text().endswith(body))
        self.assertEqual(path.read_text().count("#ifndef"), 1)

    def test_unterminated_header_does_not_modify_file_or_index(self):
        path = self.module / "broken.cpp"
        original = f"/* {PLUS}\n   Copyright (c) 2001 The plumed team\n"
        path.write_text(original)
        self.git("add", ".")
        before = self.git("diff", "--cached", "--binary")
        result = self.run_header(success=False)
        self.assertIn(b"unterminated or malformed header", result.stderr)
        self.assertEqual(path.read_text(), original)
        self.assertEqual(before, self.git("diff", "--cached", "--binary"))
        self.assertFalse(list(self.module.glob("*.tmp")))

    def test_marked_asmjit_headers_remain_unguarded(self):
        names = [
            "asmjit_apibegin.h",
            "asmjit_apiend.h",
            "asmjit-scope-begin.h",
            "asmjit-scope-end.h",
        ]
        for name in names:
            (self.module / name).write_text(
                banner() + '// PLUMED_NO_HEADER_GUARD\n#pragma push_macro("min")\n'
            )
        self.run_header()
        for name in names:
            self.assertNotIn("#ifndef", (self.module / name).read_text())

    def test_marked_header_is_included_twice(self):
        compiler = shutil.which(os.environ.get("CXX", "c++"))
        if not compiler:
            self.skipTest("a C++ compiler is needed for this fixture")
        path = self.module / "repeat.h"
        path.write_text("// PLUMED_NO_HEADER_GUARD\nconstexpr int NAME = VALUE;\n")
        self.run_header()
        subprocess.run(
            [compiler, "-x", "c++", "-fsyntax-only", "-"],
            cwd=self.module,
            input=(
                '#define NAME first\n#define VALUE 1\n#include "repeat.h"\n'
                "#undef NAME\n#undef VALUE\n"
                '#define NAME second\n#define VALUE 2\n#include "repeat.h"\n'
                'static_assert(first + second == 3, "both inclusions are required");\n'
            ),
            text=True,
            check=True,
        )

    def test_noncanonical_guard_with_nested_conditionals_and_crlf(self):
        path = self.module / "legacy.h"
        original = (
            b"/* A leading comment */\r\n#ifdef ENABLE_MODULE\r\n"
            b"#if !defined(OLD_HEADER) // old name in this comment stays\r\n"
            b"#define OLD_HEADER 1\r\n#ifdef FEATURE\r\nint x;\r\n#endif\r\n"
            b"#endif // OLD_HEADER\r\n#endif // ENABLE_MODULE"
        )
        path.write_bytes(original)
        self.run_header()
        expected = (
            original.replace(
                b"defined(OLD_HEADER)", b"defined(__PLUMED_example_legacy_h)"
            )
            .replace(b"define OLD_HEADER", b"define __PLUMED_example_legacy_h")
            .replace(b"endif // OLD_HEADER", b"endif // __PLUMED_example_legacy_h")
        )
        self.assertTrue(path.read_bytes().endswith(expected))
        self.run_header("--check", "example")

    def test_feature_conditional_and_leading_block_comment_are_preserved(self):
        path = self.module / "feature.h"
        path.write_text(
            "/* long\n comment */\n#ifndef FEATURE\n#define FEATURE\n#endif\nint x;\n"
        )
        self.run_header()
        self.assertIn(
            "comment */\n#ifndef __PLUMED_example_feature_h\n", path.read_text()
        )
        self.assertIn(
            "#ifndef FEATURE\n#define FEATURE\n#endif\nint x;\n", path.read_text()
        )

    def test_partial_guard_is_preserved_in_repeat_inclusion_header(self):
        path = self.module / "split.h"
        body = (
            "// PLUMED_NO_HEADER_GUARD\n"
            "#ifndef __PLUMED_example_split_h\n#define __PLUMED_example_split_h\n"
            "int declaration;\n#endif\n#ifdef WITH_IMPLEMENTATION\nint implementation;\n#endif\n"
        )
        path.write_text(body)
        self.run_header()
        self.assertTrue(path.read_text().endswith(body))

    def test_ambiguous_malformed_or_referenced_guards_are_rejected(self):
        path = self.module / "broken.h"
        for original in (
            "#ifndef OLD_H\n#define OLD_H\n#else\nint alternate;\n#endif\n",
            "#ifndef OLD_H\n#define WRONG_H\nint x;\n#endif\n",
            "#ifndef OLD_H\n#define OLD_H\nint x;\n",
            "#ifndef OLD_H\n#define OLD_H\n#undef OLD_H\n#endif\n",
            "#ifndef __PLUMED_example_broken_h\n#define __PLUMED_example_broken_h\n"
            "#ifndef __PLUMED_example_broken_h\n#define __PLUMED_example_broken_h\n#endif\n#endif\n",
        ):
            with self.subTest(original=original):
                path.write_text(original)
                self.run_header(success=False)
                self.assertEqual(path.read_text(), original)
        content = "#ifndef OLD_H\n#define OLD_H\nint x;\n#endif\n"
        path.write_text(content)
        (self.module / "dependent.cpp").write_text(
            "#ifdef OLD_H\nint dependent;\n#endif\n"
        )
        result = self.run_header("--file", str(path), success=False)
        self.assertIn(b"also used", result.stderr)
        self.assertEqual(path.read_text(), content)

    def test_guard_name_collision_is_rejected(self):
        first = self.module / "same-name.h"
        second = self.module / "same_name.h"
        for path in (first, second):
            path.write_text("int x;\n")
        result = self.run_header("--file", str(first), success=False)
        self.assertIn(b"collides", result.stderr)
        self.assertEqual(first.read_text(), "int x;\n")

    def test_guard_names_are_valid_identifiers(self):
        path = self.module / "hyphen-name.h"
        path.write_text("int value;\n")
        self.run_header()
        self.assertIn("#ifndef __PLUMED_example_hyphen_name_h\n", path.read_text())

    def test_build_generated_ignored_headers_are_skipped(self):
        path = self.module / "version.h"
        (self.module / ".gitignore").write_text("/version.h\n")
        original = '#define VERSION "generated"\n'
        path.write_text(original)
        self.run_header()
        self.run_header("--check", "example")
        self.assertEqual(path.read_text(), original)

    def test_existing_year_formats(self):
        for old, expected in [
            ("1998-2023", f"1998-{YEAR}"),
            ("2001,2002", f"2001-{YEAR}"),
            ("2000", f"2000-{YEAR}"),
            (str(YEAR - 1), f"{YEAR - 1},{YEAR}"),
            (str(YEAR), str(YEAR)),
        ]:
            path = self.module / "years.cpp"
            path.write_text(banner(old) + "int value;\n")
            self.run_header()
            self.assertIn(f"Copyright (c) {old} The plumed team", path.read_text())
            self.run_header("--update-years", "example")
            self.assertIn(f"Copyright (c) {expected} The plumed team", path.read_text())

    def test_normalization_is_independent_of_year_for_existing_files(self):
        path = self.module / "years.cpp"
        original = (banner("2001-2024") + "int value;\n").encode()
        for year in (2024, 2025, 2026):
            self.assertEqual(
                NORMALIZE.normalize(path, original, None, False, year)[0], original
            )
        updated = NORMALIZE.normalize(path, original, None, True, 2025)[0]
        self.assertIn(b"2001-2025", updated)
        self.assertEqual(
            NORMALIZE.normalize(path, updated, None, True, 2025)[0], updated
        )

    def test_history_and_untracked_fallback(self):
        history = self.module / "history.cpp"
        history.write_text("int value;\n")
        self.git("add", ".")
        self.git("commit", "-qm", "Initial test file")
        self.env["GIT_AUTHOR_DATE"] = "2010-01-01T12:00:00+0000"
        history.write_text("int value;\nint other;\n")
        self.git("add", ".")
        self.git("commit", "-qm", "Earlier author year")
        new = self.module / "new.cpp"
        new.write_text("int newly_added;\n")
        self.run_header()
        self.assertIn(f"Copyright (c) 2010-{YEAR} The plumed team", history.read_text())
        self.assertIn(f"Copyright (c) {YEAR} The plumed team", new.read_text())

    def test_custom_copyright_is_stable(self):
        (self.module / "COPYRIGHT").write_text("Custom copyright 1990-2000\n")
        path = self.module / "custom.cpp"
        path.write_text(banner(closing=72) + "int value;\n")
        self.run_header()
        self.assertEqual(
            path.read_text(),
            f"/* {PLUS}\nCustom copyright 1990-2000\n{PLUS} */\nint value;\n",
        )
        first = path.read_bytes()
        self.run_header("--update-years", "example")
        self.assertEqual(first, path.read_bytes())

    def test_explicit_file_attribution_and_generated_file_are_retained(self):
        (self.module / "COPYRIGHT").write_text("Module copyright\n")
        path = self.module / "mixed.cpp"
        generated = self.module / "generated.h"
        original = (
            f"/* {PLUS}\nFile copyright\n{PLUS} */\n"
            "// PLUMED_FILE_COPYRIGHT\nint value;\n"
        )
        output = (
            "// PLUMED_GENERATED\n#ifndef __PLUMED_example_generated_h\n"
            "#define __PLUMED_example_generated_h\n#endif\n"
        )
        path.write_text(original)
        generated.write_text(output)
        self.run_header("--update-years", "example")
        self.assertEqual(path.read_text(), original)
        self.assertEqual(generated.read_text(), output)

    def test_check_compares_working_copy_and_does_not_change_index(self):
        path = self.module / "a space.h"
        path.write_text("int unstaged;\n")
        self.run_header()
        self.git("commit", "-qm", "Normalized file")
        path.write_text(path.read_text().replace("unstaged", "staged"))
        self.git("add", "--", str(path))
        path.write_text(path.read_text().replace("__PLUMED_example_a_space_h", "OLD_H"))
        before = self.git("diff", "--binary", "HEAD")
        index = self.git("diff", "--cached", "--binary")
        shadow = self.root / "out of tree"
        shadow.mkdir()
        (shadow / path.name).symlink_to(path)
        result = self.run_header(
            "--check", "--file", path.name, success=False, cwd=shadow
        )
        self.assertEqual(result.returncode, 1)
        self.assertIn(b"plmd_header", result.stderr)
        self.assertEqual(before, self.git("diff", "--binary", "HEAD"))
        self.assertEqual(index, self.git("diff", "--cached", "--binary"))
        self.run_header("--file", path.name, cwd=shadow)
        self.run_header("--check", "--file", str(path))

    def test_git_file_is_supported(self):
        storage = self.root / "git-storage"
        shutil.move(self.root / ".git", storage)
        (self.root / ".git").write_text(f"gitdir: {storage}\n")
        (self.module / "new.cpp").write_text("int value;\n")
        self.run_header()


if __name__ == "__main__":
    unittest.main()
