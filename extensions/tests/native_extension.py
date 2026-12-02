#!/usr/bin/env python3
"""Build a normally built-in module as a separate library in an isolated tree."""

import os
import shutil
import subprocess
import tempfile
import venv
from pathlib import Path

source = Path(__file__).resolve().parents[2]
environment = dict(os.environ)
environment.pop("PLUMED_AUTOLOAD", None)
environment.pop("PLUMED_ROOT", None)
environment.pop("PLUMED_MODULEPATH", None)
environment.pop("PLUMED_KERNEL", None)
environment.pop("PYTHONPATH", None)


def run(*command, env=environment, expected=0, **kwargs):
    result = subprocess.run(command, env=env, check=False, **kwargs)
    assert result.returncode == expected, (command, result.returncode, result.stderr)
    return result


with tempfile.TemporaryDirectory(prefix="plumed-native-ext-") as directory:
    scratch = Path(directory)
    interpreter = scratch / "python"
    venv.create(interpreter, with_pip=False)
    python = interpreter / "bin/python"
    run(
        python,
        "-I",
        "-c",
        "import importlib.util; assert importlib.util.find_spec('yaml') is None",
    )
    tree = scratch / "source"
    shutil.copytree(
        source,
        tree,
        symlinks=True,
        ignore=shutil.ignore_patterns(
            ".git", "_extensions", "autom4te.cache", "__pycache__", "Makefile.conf"
        ),
    )
    declaration = tree / "src/refdist/module.yml"
    declaration.write_text(declaration.read_text() + "\nplacement: extension\n")
    prefix = scratch / "prefix"
    libdir = prefix / "lib64"
    stage = scratch / "stage"
    configure = (
        "./configure",
        "--disable-mpi",
        "--disable-openmp",
        "--disable-python",
        "--disable-static-archive",
        "--disable-doc",
        f"EXTENSION_PYTHON={python}",
        f"--prefix={prefix}",
        f"--libdir={libdir}",
    )
    run(*configure, "--enable-modules=none:+setup:+cltools:+refdist", cwd=tree)
    build = (os.environ.get("MAKE", "make"), "-j" + os.environ.get("CPU_COUNT", "4"))
    run(*build, cwd=tree)
    registers = tree / "_extensions/native/plumed/plugins"
    assert (registers / "refdist.plumed").is_file()
    extra_registrations = scratch / "extra-registrations"
    run(
        "sh",
        "-ec",
        '. "$1"; test "$PLUMED_MODULEPATH" = "$2"; shift 2; exec plumed "$@"',
        "sh",
        tree / "sourceme.sh",
        os.pathsep.join(map(str, (registers, extra_registrations))),
        "--load-module=refdist",
        "modules",
        "-q",
        "--has",
        "refdist",
        cwd=scratch,
        env=dict(environment, PLUMED_MODULEPATH=str(extra_registrations)),
    )
    assert not prefix.exists()

    compiled_objects = {
        obj: obj.stat().st_mtime_ns
        for obj in (tree / "_extensions/native/refdist").glob("*.o")
    }
    assert compiled_objects

    run(
        *build,
        "install",
        f"DESTDIR={stage}",
        cwd=tree,
    )
    staged_prefix = stage / prefix.relative_to("/")
    staged_prefix.rename(prefix)
    recompiled = [
        obj.name
        for obj, modified in compiled_objects.items()
        if obj.stat().st_mtime_ns != modified
    ]
    assert not recompiled, f"make install recompiled extension objects: {recompiled}"
    assert not list((tree / "_extensions/native-install/refdist").glob("*.o"))
    program = prefix / "bin/plumed"
    manifest = libdir / ".plumed-native-extensions"
    assert manifest.stat().st_mode & 0o077 == 0
    registration = libdir / "plumed/plugins/refdist.plumed"
    assert registration.is_file()
    assert "requires \n" in registration.read_text()
    missing = run(
        program,
        "--load-module=missing-module",
        "modules",
        expected=1,
        capture_output=True,
        text=True,
    )
    assert (
        "Module missing-module is unavailable in this PLUMED installation"
        in missing.stderr
    )
    run(program, "modules", "-q", "--has", "refdist", expected=1)
    run(program, "--load-module=refdist", "modules", "-q", "--has", "refdist")
    run(
        program,
        "modules",
        "-q",
        "--has",
        "refdist",
        env=dict(environment, PLUMED_AUTOLOAD="1", PLUMED_PROGRAM_NAME=str(program)),
    )
    input_file = scratch / "plumed.dat"
    input_file.write_text("LOAD MODULE=refdist\n")
    run(program, "driver", "--noatoms", "--plumed", input_file, cwd=scratch)

    own_library = next(libdir.glob("libplumed-ext-refdist.*"))
    if own_library.suffix == ".so" and shutil.which("readelf"):
        dynamic = run("readelf", "-d", own_library, capture_output=True, text=True)
        assert "$ORIGIN" in dynamic.stdout
        assert "${exec_prefix}" not in dynamic.stdout
    assert (
        Path(
            run(
                program,
                "--load-module=refdist",
                "modules",
                "--library",
                "refdist",
                capture_output=True,
                text=True,
            ).stdout.strip()
        )
        == own_library.resolve()
    )
    run(
        *configure,
        "--enable-modules=none:+setup:+cltools:+refdist",
        "--program-suffix=-alternate",
        cwd=tree,
    )
    run(*build, "install", cwd=tree)
    alternate = prefix / "bin/plumed-alternate"
    alternate_library = libdir / own_library.name.replace(
        "libplumed-", "libplumed-alternate-", 1
    )
    assert (libdir / "plumed-alternate/plugins/refdist.plumed").is_file()
    assert alternate_library.is_file()
    run(
        alternate,
        "modules",
        "-q",
        "--has",
        "refdist",
        env=dict(environment, PLUMED_AUTOLOAD="1", PLUMED_PROGRAM_NAME=str(alternate)),
    )
    run(program, "--load-module=refdist", "modules", "-q", "--has", "refdist")
    independently_installed = [
        libdir / own_library.name.replace("refdist", "other"),
        registration.with_name("other.plumed"),
        prefix / "include/plumed/other/header.h",
    ]
    for artifact in independently_installed:
        artifact.parent.mkdir(parents=True, exist_ok=True)
        artifact.write_text("separate installation fixture\n")
    run(
        *configure,
        "--enable-modules=none:+setup:+cltools:+refdist",
        "--with-module-placement=refdist=kernel",
        cwd=tree,
    )
    run(*build, "install", cwd=tree)
    run(program, "config", "-q", "module", "refdist")
    run(program, "modules", "-q", "--has", "refdist")
    for artifact in (
        own_library,
        registration,
        registration.with_suffix(".json"),
    ):
        assert not artifact.exists(), artifact
    run("make", "uninstall", cwd=tree, input="yes\n", text=True)
    for artifact in independently_installed:
        assert artifact.is_file(), artifact
    run(alternate, "--load-module=refdist", "modules", "-q", "--has", "refdist")

print(
    "Native extension build, staged installation, explicit load, and ownership cleanup passed"
)
