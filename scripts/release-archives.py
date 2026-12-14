#!/usr/bin/env python3
"""Split a full PLUMED release tarball, including data required by the manuals."""

import argparse
import gzip
from pathlib import Path, PurePosixPath
import posixpath
import re
import shutil
import tarfile
import tempfile


DOC_DIRS = {"user-doc", "developer-doc", "new-manual"}
DOC_SOURCE_SUFFIXES = {".c", ".cpp", ".h", ".md", ".txt"}
FIXTURE_SETTING = re.compile(r"\b(?:MOLFILE|INPUTFILES|AUXFILE|AUXFOLDER)=([^\s`<>]+)")


def documentation_fixtures(archive, members):
    paths = set()
    for path, member in members.items():
        if not member.isfile() or path.suffix not in DOC_SOURCE_SUFFIXES:
            continue
        if path.parts[0] not in DOC_DIRS | {"src"}:
            continue
        with archive.extractfile(member) as source:
            for line in source:
                if b"#SETTINGS" not in line:
                    continue
                for setting in FIXTURE_SETTING.findall(line.decode(errors="replace")):
                    for name in setting.split(","):
                        if name.startswith("regtest/"):
                            paths.add(PurePosixPath(posixpath.normpath(name)))

    fixtures = set()
    pending = list(paths)
    while pending:
        path = pending.pop()
        if path in fixtures:
            continue
        if path.parts[0] != "regtest" or path not in members:
            raise ValueError(f"Documentation fixture is missing from regtest: {path}")
        fixtures.add(path)
        member = members[path]
        if member.isdir():
            pending.extend(child for child in members if path in child.parents)
        if member.issym():
            target = posixpath.normpath(
                posixpath.join(str(path.parent), member.linkname)
            )
            pending.append(PurePosixPath(target))
    return fixtures


def split_archive(version):
    prefix = PurePosixPath(f"plumed-{version}")
    with (
        tempfile.TemporaryFile() as unpacked,
        tempfile.TemporaryDirectory(dir=".") as stage,
    ):
        # Expand once so the payload can be read in any order without rewinding gzip.
        with gzip.open(f"{prefix}.tgz", "rb") as compressed:
            shutil.copyfileobj(compressed, unpacked)
        unpacked.seek(0)
        with tarfile.open(fileobj=unpacked, mode="r:") as full:
            members = {
                PurePosixPath(member.name).relative_to(prefix): member
                for member in full
            }
            top = {path: path.parts[0] if path.parts else "" for path in members}
            docs = {path for path, directory in top.items() if directory in DOC_DIRS}
            tests = {path for path, directory in top.items() if directory == "regtest"}
            if not docs or not tests:
                raise ValueError(
                    "The full archive must include the manuals and regtest"
                )
            fixtures = documentation_fixtures(full, members)
            parts = {
                "src": members.keys() - docs - tests,
                "doc": docs | fixtures,
                "test": tests,
            }
            for part, paths in parts.items():
                with tarfile.open(
                    Path(stage, f"plumed-{part}-{version}.tgz"), "w:gz"
                ) as output:
                    for path, member in members.items():
                        if path in paths:
                            output.addfile(
                                member,
                                full.extractfile(member) if member.isfile() else None,
                            )
        for part in parts:
            name = f"plumed-{part}-{version}.tgz"
            Path(stage, name).replace(name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "version", help="Version in the filename of the full release archive"
    )
    args = parser.parse_args()
    if not re.fullmatch(r"[0-9][0-9A-Za-z._-]*", args.version):
        parser.error("invalid release version")
    split_archive(args.version)
