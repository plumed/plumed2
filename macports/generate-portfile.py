#!/usr/bin/env python3
"""Render MacPorts recipes for the recorded Git tree or an official release."""
import argparse
import gzip
import hashlib
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "extensions"))
from inventory import build_modules, kernel_modules


def git(*args):
    return subprocess.check_output(["git", "-C", str(ROOT), *args], text=True).strip()


def checksum_lines(archive):
    hashes = [hashlib.new(name) for name in ("ripemd160", "sha256")]
    size = 0
    with archive.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            size += len(chunk)
            for digest in hashes:
                digest.update(chunk)
    values = [f"{digest.name:<7} {digest.hexdigest()}" for digest in hashes]
    values.append(f"size    {size}")
    return "checksums           " + " \\\n                    ".join(values)


def source_description(archive, distname, master_sites):
    return (
        f"distname            {distname}\n"
        f"distfiles           {archive.name}\n"
        f"master_sites        {master_sites}\n"
        "dist_subdir         plumed\n"
        + checksum_lines(archive)
    )


def build_checkout_archive(path, distname, commit):
    # Quote ref and prefix as separate arguments. The tar is streamed and gzip
    # stores no timestamp or local filesystem path in its header.
    with path.open("wb") as target, gzip.GzipFile(
        filename="", mode="wb", fileobj=target, mtime=0
    ) as compressed:
        command = ["git", "-C", str(ROOT), "archive", f"--prefix={distname}/", commit]
        with subprocess.Popen(command, stdout=subprocess.PIPE) as archive:
            shutil.copyfileobj(archive.stdout, compressed)
            if archive.wait() != 0:
                raise RuntimeError(f"Git could not archive {commit}")


def render(stage, version, revision, archive, distname, local):
    site = (
        'file://${filespath}/'
        if local
        else f"https://github.com/plumed/plumed2/releases/download/v{version}/"
    )
    replacements = {
        "@_VERSION_@": version,
        "@_REVISION_@": str(revision),
        "@_FETCH_@": source_description(archive, distname, site),
        "@_KERNEL_MODULES_@": ":".join(kernel_modules(build_modules())),
    }
    for template, port in [
        ("Portfile.in", "science/plumed"),
        ("PortfilePython.in", "python/py-plumed"),
    ]:
        dest = stage / port
        dest.mkdir(parents=True)
        text = (HERE / template).read_text()
        for token, value in replacements.items():
            text = text.replace(token, value)
        (dest / "Portfile").write_text(text)
        if local:
            (dest / "files").mkdir()
            os.link(archive, dest / "files" / archive.name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE / "ports")
    parser.add_argument("--revision", type=int, default=0)
    parser.add_argument("--release", type=Path, metavar="PLUMED-SRC-X.Y.Z.TGZ")
    args = parser.parse_args()
    output = args.output.resolve()
    if args.revision < 0:
        parser.error("--revision must be nonnegative")
    if output.exists():
        parser.error(f"{output} already exists. Choose a fresh --output directory.")
    version_line = [
        line for line in (ROOT / "VERSION.txt").read_text().splitlines()
        if line.strip() and not line.startswith("#")
    ][0]
    version, _, _qualifier = version_line.partition("-")
    if not re.fullmatch(r"[0-9]+\.[0-9]+\.[0-9]+", version):
        parser.error(f"unexpected PLUMED version {version_line!r}")

    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".plumed-ports-", dir=output.parent) as tmp:
        stage = Path(tmp) / "ports"
        if args.release:
            archive = args.release.resolve()
            if archive.name != f"plumed-src-{version}.tgz" or not archive.is_file():
                parser.error(f"--release requires the plumed-src-{version}.tgz release archive")
            distname = f"plumed-{version}"
        else:
            if git("status", "--porcelain", "--untracked-files=no"):
                parser.error("commit tracked changes before generating a checkout archive")
            commit = git("rev-parse", "HEAD")
            distname = f"plumed-checkout-{commit}"
            archive = Path(tmp) / f"{distname}.tar.gz"
            build_checkout_archive(archive, distname, commit)
        render(stage, version, args.revision, archive, distname, not args.release)
        if not args.release:
            shutil.copytree(HERE / "chemfiles", stage / "science" / "chemfiles")
        stage.rename(output)


if __name__ == "__main__":
    main()
