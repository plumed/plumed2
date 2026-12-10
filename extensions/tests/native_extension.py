#!/usr/bin/env python3
"""Build a normally built-in module as a separate library in an isolated tree."""

import os
import shlex
import shutil
import subprocess
import sys
import tempfile
import venv
from pathlib import Path

source = Path(__file__).resolve().parents[2]
environment = dict(os.environ)
environment.pop("PLUMED_AUTOLOAD", None)
environment.pop("PLUMED_ROOT", None)
environment.pop("PLUMED_MODULE_PATH", None)
environment.pop("PLUMED_MODULE_OVERRIDE", None)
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
    (tree / "src/refdist/AutoloadProbe.cpp").write_text(
        """#include "core/Action.h"
#include "core/ActionRegister.h"
namespace PLMD {
class AutoloadProbe: public Action {
public:
  using Action::Action;
  void calculate() override {}
  void apply() override {}
};
PLUMED_REGISTER_ACTION(AutoloadProbe,"AUTOLOAD_PROBE")
// Known to the source map but absent from the compiled extension.
#if 0
PLUMED_REGISTER_ACTION(AutoloadProbe,"AUTOLOAD_NOT_COMPILED")
#endif
}
"""
    )
    (tree / "src/refdist/AutoloadTool.cpp").write_text(
        """#include "core/CLTool.h"
#include "core/CLToolRegister.h"
namespace PLMD {
class AutoloadTool: public CLTool {
public:
  explicit AutoloadTool(const CLToolOptions& options):CLTool(options) {
    inputdata=inputType::commandline;
  }
  static void registerKeywords(Keywords& keys) {
    CLTool::registerKeywords(keys);
  }
  std::string description() const override {
    return "probe extension command autoload";
  }
  int main(FILE*,FILE* output,Communicator&) override {
    std::fputs("command loaded\\n",output);
    return 0;
  }
};
PLUMED_REGISTER_CLTOOL(AutoloadTool,"autoload-probe")
}
"""
    )
    (tree / "src/setup/AutoloadShortcut.cpp").write_text(
        """#include "core/ActionRegister.h"
#include "core/ActionShortcut.h"
namespace PLMD {
class AutoloadShortcut: public ActionShortcut {
public:
  static void registerKeywords(Keywords& keys) {
    ActionShortcut::registerKeywords(keys);
    keys.needsAction("AUTOLOAD_PROBE");
  }
  explicit AutoloadShortcut(const ActionOptions& options)
    : Action(options), ActionShortcut(options) {
    readInputLine(getShortcutLabel()+": AUTOLOAD_PROBE");
  }
};
PLUMED_REGISTER_ACTION(AutoloadShortcut,"AUTOLOAD_SHORTCUT")
}
"""
    )
    (tree / "src/drr/AutoloadAlternative.cpp").write_text(
        '#if 0\nPLUMED_REGISTER_ACTION(Alternative,"AUTOLOAD_PROBE")\n#endif\n'
    )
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
    modules = "--enable-modules=none:+setup:+cltools:+refdist"
    split_dependency = "--with-module-placement=function=extension"
    run(*configure, modules, split_dependency, cwd=tree)
    build = (os.environ.get("MAKE", "make"), "-j" + os.environ.get("CPU_COUNT", "4"))
    prepared = run(*build, cwd=tree, stdout=subprocess.PIPE, text=True)
    assert "PLUMED has been installed" not in prepared.stdout
    install_tools = scratch / "install-tools"
    install_tools.mkdir()
    for tool in (
        "bash",
        "sh",
        "make",
        "cmp",
        "mkdir",
        "dirname",
        "find",
        "sort",
        "cp",
        "mktemp",
        "mv",
        "rm",
        "rmdir",
        "cksum",
    ):
        (install_tools / tool).symlink_to(shutil.which(tool))
    install_environment = dict(environment, PATH=str(install_tools))
    registers = tree / "_extensions/native/plumed/plugins"
    assert (registers / "refdist.plumed").is_file()
    extra_registrations = scratch / "extra-registrations"
    run(
        "sh",
        "-ec",
        '. "$1"; test "$PLUMED_MODULE_PATH" = "$2"; shift 2; exec plumed "$@"',
        "sh",
        tree / "sourceme.sh",
        os.pathsep.join(map(str, (registers, extra_registrations))),
        "--load-module=refdist",
        "modules",
        "-q",
        "--has",
        "refdist",
        cwd=scratch,
        env=dict(environment, PLUMED_MODULE_PATH=str(extra_registrations)),
    )
    assert not prefix.exists()

    stale = registers / "stale.plumed"
    stale.write_text("module stale\nbuild old\nlibrary ../../missing.so\n")
    stale.with_suffix(".json").write_text("{}\n")
    (tree / "vim/.syntax.stamp").unlink()
    (tree / "json/syntax.json").unlink()
    run(build[0], "-n", "install", cwd=tree)
    assert not prefix.exists()
    run(*build, cwd=tree)
    site = tree / "new-manual/site"
    site.mkdir()
    (site / "index.html").write_text("manual generated after make\n")
    (tree / "src/refdist/module.yml").touch()

    compiled_objects = {
        obj: obj.stat().st_mtime_ns
        for obj in (tree / "_extensions/native/refdist").glob("*.o")
    }
    assert compiled_objects

    result = run(
        *build,
        "install",
        f"DESTDIR={stage}",
        "CC=false",
        "CXX=false",
        "EXTENSION_PYTHON=false",
        cwd=tree,
        env=install_environment,
        capture_output=True,
        text=True,
    )
    assert "PLUMED has been installed" in result.stdout
    assert "newer than the prepared installation" in result.stderr
    staged_prefix = stage / prefix.relative_to("/")
    staged_prefix.rename(prefix)
    installed_manual = prefix / "share/doc/plumed/user-doc/html/index.html"
    assert installed_manual.read_text() == "manual generated after make\n"
    (site / "index.html").write_text("manual published separately\n")
    run(build[0], "-C", "src", "install-html", cwd=tree)
    site.rename(scratch / "previous-site")
    run(*build, "install", cwd=tree, env=install_environment)
    assert installed_manual.read_text() == "manual published separately\n"
    assert not stale.exists()
    assert not stale.with_suffix(".json").exists()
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
    assert (libdir / "plumed/vim/help/AUTOLOAD_PROBE.txt").is_file()
    assert "requires function\n" in registration.read_text()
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
    invalid = run(
        program,
        "--load-module=../refdist",
        "modules",
        expected=1,
        capture_output=True,
        text=True,
    )
    assert "Invalid module name: ../refdist" in invalid.stderr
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
    kernel = next(libdir.glob("libplumedKernel.*"))
    probe = scratch / "autoload"
    run(
        *shlex.split(os.environ.get("CXX", "c++")),
        "-std=c++17",
        f"-I{prefix / 'include'}",
        source / "extensions/tests/autoload.cpp",
        "-o",
        probe,
        *(["-ldl"] if sys.platform.startswith("linux") else []),
    )
    run(probe, kernel, "on-demand")
    for setting, mode in (("AUTO", "on-demand"), ("0", "explicit"), ("1", "eager")):
        run(probe, kernel, mode, env=dict(environment, PLUMED_AUTOLOAD=setting))
    command = run(program, "autoload-probe", capture_output=True, text=True)
    assert "command loaded" in command.stdout
    disabled = run(
        program,
        "autoload-probe",
        expected=1,
        env=dict(environment, PLUMED_AUTOLOAD="0"),
        capture_output=True,
        text=True,
    )
    assert "--load-module=refdist" in disabled.stderr
    run(
        program,
        "--load-module=refdist",
        "autoload-probe",
        env=dict(environment, PLUMED_AUTOLOAD="0"),
    )
    invalid_mode = run(
        program,
        "info",
        "--root",
        expected=1,
        env=dict(environment, PLUMED_AUTOLOAD="yes"),
        capture_output=True,
        text=True,
    )
    assert (
        "Invalid PLUMED_AUTOLOAD value 'yes'. Expected 0, 1, or AUTO."
        in invalid_mode.stderr
    )
    run(program, "manual", "--action", "AUTOLOAD_PROBE", capture_output=True)
    regtests = scratch / "regtest"
    fixture = regtests / "native/rt-autoload"
    fixture.mkdir(parents=True)
    (regtests / "scripts").symlink_to(
        source / "regtest/scripts", target_is_directory=True
    )
    (fixture / "config").write_text(
        'type=driver\nplumed_modules=refdist\narg="--noatoms --plumed plumed.dat"\n'
    )
    (fixture / "plumed.dat").write_text("probe: AUTOLOAD_PROBE\n")
    run(
        "bash",
        source / "regtest/scripts/run",
        cwd=fixture,
        env=dict(
            environment,
            PLUMED_PROGRAM_NAME=str(program),
            PLUMED_REGTEST_FORCE_REQUIREMENTS="no",
            PLUMED_CLI_PROGRAM_NAME="",
        ),
    )
    report = (fixture / "report.txt").read_text()
    assert "Checking for refdist module" in report, report
    assert "FAILURE" not in report, report
    assert "Action AUTOLOAD_PROBE" in (fixture / "tmp/out").read_text(), report
    html = scratch / "example.html"
    run(
        program,
        "gen_example",
        "--plumed",
        fixture / "plumed.dat",
        "--out",
        html,
        "--name",
        "autoload",
        "--status",
        "working",
        cwd=scratch,
    )
    assert "AUTOLOAD_PROBE" in html.read_text()
    alternative = extra_registrations / "drr.plumed"
    alternative.parent.mkdir()
    build_identity = next(
        line
        for line in registration.read_text().splitlines()
        if line.startswith("build ")
    )
    alternative.write_text(
        f"module drr\n{build_identity}\nlibrary never-open-this-library.so\n"
    )
    run(
        probe,
        kernel,
        "ambiguous",
        env=dict(environment, PLUMED_MODULE_PATH=str(extra_registrations)),
    )
    # A conflict with another copy of the same installed module should only
    # affect requests for that module.
    alternative.unlink()
    duplicate = extra_registrations / "refdist.plumed"
    duplicate.write_text(
        f"module refdist\n{build_identity}\nlibrary other-refdist.so\n"
    )
    registry_environment = dict(
        environment, PLUMED_MODULE_PATH=str(extra_registrations)
    )
    run(program, "info", "--root", env=registry_environment, capture_output=True)
    conflicted = run(
        program,
        "driver",
        "--noatoms",
        "--plumed",
        fixture / "plumed.dat",
        env=registry_environment,
        expected=1,
        capture_output=True,
        text=True,
    )
    assert "Ambiguous module refdist" in conflicted.stderr
    duplicate.unlink()
    registration_text = registration.read_text()
    try:
        registration.write_text(
            registration_text.replace(build_identity, "build wrong")
        )
        mismatch = run(
            program,
            "driver",
            "--noatoms",
            "--plumed",
            fixture / "plumed.dat",
            expected=1,
            capture_output=True,
            text=True,
        )
        assert "On-demand loading for action AUTOLOAD_PROBE failed" in mismatch.stderr
        assert "was built for a different PLUMED base" in mismatch.stderr
        registration.unlink()
        missing_provider = run(
            program,
            "driver",
            "--noatoms",
            "--plumed",
            fixture / "plumed.dat",
            expected=1,
            capture_output=True,
            text=True,
        )
        assert "Module refdist is not installed." in missing_provider.stderr
        assert "LOAD MODULE=refdist" not in missing_provider.stderr
    finally:
        registration.write_text(registration_text)
    function_library = next(libdir.glob("libplumed-ext-function.*"))
    overrides = os.pathsep.join(
        (f"refdist={own_library}", f"function={function_library}")
    )
    run(
        probe,
        kernel,
        "on-demand",
        env=dict(environment, PLUMED_MODULE_OVERRIDE=overrides),
    )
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
    # Force a file update to fail after earlier entries have been replaced.
    # The previously installed files and manifest must survive that failure.
    before_install = libdir / "plumed/fortran/plumed.f90"
    previous_contents = before_install.read_bytes() + b"\n! previous install\n"
    before_install.write_bytes(previous_contents)
    blocked = libdir / "plumed/src/lib/Plumed.inc"
    saved = blocked.with_suffix(".saved")
    blocked.rename(saved)
    blocked.mkdir()
    previous_manifest = manifest.read_bytes()
    failed = run(
        *build, "install", cwd=tree, expected=2, stderr=subprocess.PIPE, text=True
    )
    assert f"cannot install a file over {blocked}" in failed.stderr, failed.stderr
    assert before_install.read_bytes() == previous_contents
    assert manifest.read_bytes() == previous_manifest
    blocked.rmdir()
    saved.rename(blocked)
    run(program, "--load-module=refdist", "modules", "-q", "--has", "refdist")

    alternate_bin = prefix / "tools-bin"
    alternate_include = prefix / "headers"
    run(
        *configure,
        modules,
        split_dependency,
        "--program-suffix=-alternate",
        f"--bindir={alternate_bin}",
        f"--includedir={alternate_include}",
        cwd=tree,
    )
    run(*build, "install", cwd=tree)
    alternate = alternate_bin / "plumed-alternate"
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
    run(
        "./configure",
        f"--with-extension-base={alternate}",
        "--enable-extension-modules=annfunc",
        cwd=tree,
    )
    extension_record = libdir / "plumed-alternate/plugins/annfunc.plumed"
    run(*build, cwd=tree)
    alternate_kernel = kernel.with_name(
        kernel.name.replace("libplumed", "libplumed-alternate", 1)
    )
    saved_kernel = alternate_kernel.with_suffix(".saved")
    alternate_kernel.rename(saved_kernel)
    try:
        alternate_kernel.write_text("changed base\n")
        failed = run(
            *build,
            "install",
            cwd=tree,
            env=install_environment,
            expected=2,
            stderr=subprocess.PIPE,
            text=True,
        )
        assert "The installed base changed" in failed.stderr, failed.stderr
        assert not extension_record.exists()
    finally:
        saved_kernel.replace(alternate_kernel)
    run(
        *build,
        "install",
        f"DESTDIR={stage}",
        "EXTENSION_PYTHON=false",
        cwd=tree,
        env=install_environment,
    )
    assert (stage / extension_record.relative_to("/")).is_file()
    assert not extension_record.exists()
    run(*build, "install", cwd=tree)
    run(
        alternate,
        "--load-module=annfunc",
        "modules",
        "-q",
        "--has",
        "annfunc",
        "function",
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
        modules,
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
    remaining_doc = prefix / "share/doc/plumed/README.local"
    remaining_doc.parent.mkdir(parents=True, exist_ok=True)
    remaining_doc.write_text("site documentation\n")
    run("make", "uninstall", cwd=tree, input="yes\n", text=True)
    for artifact in (
        prefix / "bin/plumed-config",
        libdir / "libplumedWrapper.a",
        *(
            libdir / "pkgconfig" / f"plumed{suffix}.pc"
            for suffix in ("", "Internals", "Wrapper")
        ),
    ):
        assert not artifact.exists(), artifact
    assert remaining_doc.is_file()
    for artifact in independently_installed:
        assert artifact.is_file(), artifact
    run(alternate, "--load-module=refdist", "modules", "-q", "--has", "refdist")

print(
    "Native extension build, staged installation, explicit load, and ownership cleanup passed"
)
