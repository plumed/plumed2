#!/usr/bin/env python3

"""Check the size of files in a PLUMED Git checkout."""

import os
import stat
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LIMIT = 2 * 1024**2
EXCEPTIONS = ROOT / "regtest/scripts/file-size-exceptions.tsv"


def read_exceptions():
    limits = {}
    for number, line in enumerate(
        EXCEPTIONS.read_text(encoding="utf-8").splitlines(), 1
    ):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        try:
            path, size, reason = line.split("\t", 2)
            maximum = int(size)
            if not path or path in limits or maximum <= LIMIT or not reason.strip():
                raise ValueError
        except ValueError:
            raise SystemExit(
                f"{EXCEPTIONS}:{number}: expected a unique path, a byte cap above {LIMIT}, and a reason"
            ) from None
        limits[path] = maximum
    return limits


def main():
    limits = read_exceptions()
    files = subprocess.check_output(
        ["git", "ls-files", "-z", "--cached", "--others", "--exclude-standard"],
        cwd=ROOT,
    )
    violations = []
    for name in sorted(set(files.split(b"\0")) - {b""}):
        path = os.fsdecode(name)
        if path.lower().endswith(".gz"):
            continue
        try:
            info = (ROOT / path).lstat()
        except (FileNotFoundError, NotADirectoryError):
            continue  # Tracked path is absent from the working tree.
        maximum = limits.get(path, LIMIT)
        if stat.S_ISREG(info.st_mode) and info.st_size > maximum:
            violations.append(f"  {path!r}: {info.st_size} bytes (limit {maximum})")

    if violations:
        print("Files exceed the PLUMED checkout size limit:")
        print("\n".join(violations))
        print(
            "Compress fixtures with gzip, share identical files via extra_files, or trim unused data."
        )
        print(
            "Add a path-specific exception with a reason and a byte cap only as a last resort."
        )
        print("See regtest/README.")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
