#!/usr/bin/env python3
"""Exercise Linux configure RPATH handling and installed/build-tree loading."""

import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

source = Path(__file__).resolve().parents[1]
current_version = re.search(
    r"^(\d+\.\d+)", (source / "VERSION.txt").read_text(), re.MULTILINE
)[1]


def run(*args, cwd=source, env=None, **kwargs):
    print("+", shlex.join(str(arg) for arg in args), flush=True)
    try:
        return subprocess.check_output(
            args, cwd=cwd, env=env, text=True, **kwargs
        ).strip()
    except subprocess.CalledProcessError as error:
        print(error.output, flush=True)
        raise


def make_variable(name):
    return run(
        "make",
        "--no-print-directory",
        "-s",
        "-f",
        "Makefile.conf",
        "-f",
        "-",
        "print",
        input=f"$(info $({name}))\nprint:\n\t@:\n",
    )


def tags(path):
    output = run("readelf", "-d", str(path))
    print(output, flush=True)
    return re.findall(r"\((RPATH|RUNPATH)\).*?\[(.*?)\]", output)


def check_tags(path, expected):
    actual = tags(path)
    assert actual == [("RUNPATH", expected)], (path, actual, expected)
    assert all(actual[0][1].split(":")), actual


def check_runtime_wrapper(prefix, scratch, env, cc):
    # Link only the installed wrapper and look for a kernel-only symbol.
    probe = scratch / "runtime-wrapper.c"
    probe.write_text("""
#include <assert.h>
#include <dlfcn.h>
#include <stddef.h>
#include <plumed/wrapper/Plumed.h>

int main(int argc, char **argv) {
    assert(argc == 2);
    plumed client = plumed_create();
    assert(plumed_valid(client));
    assert((dlsym(RTLD_DEFAULT, "plumed_symbol_table") != NULL) == (argv[1][0] == '1'));
    plumed_finalize(client);
    return 0;
}
""")
    executable = scratch / "runtime-wrapper"
    run(
        *cc,
        f"-I{prefix / 'include'}",
        probe,
        prefix / "lib/libplumedWrapper.a",
        "-ldl",
        "-o",
        executable,
        env=env,
    )
    probe_env = dict(
        env, PLUMED_AUTOLOAD="0", PLUMED_KERNEL=str(prefix / "lib/libplumedKernel.so")
    )
    run(executable, "0", env=probe_env)
    run(executable, "1", env=dict(probe_env, PLUMED_LOAD_NAMESPACE="GLOBAL"))


def check_shared_wrapper_lifetime(prefix, scratch, env, cc, directory):
    probe = scratch / "shared-wrapper-lifetime.c"
    probe.write_text("""
#include <assert.h>
#include <dlfcn.h>
#include <stdlib.h>
#include <plumed/wrapper/Plumed.h>

static plumed client;
static void (*finalize)(plumed);

static void finalize_client(void) {
    finalize(client);
}

static void *load_client(const char *path) {
    void *wrapper = dlopen(path, RTLD_NOW | RTLD_LOCAL);
    assert(wrapper);
    plumed (*create)(void) = dlsym(wrapper, "plumed_create");
    int (*valid)(plumed) = dlsym(wrapper, "plumed_valid");
    finalize = dlsym(wrapper, "plumed_finalize");
    assert(create && valid && finalize);
    client = create();
    assert(valid(client));
    return wrapper;
}

int main(int argc, char **argv) {
    assert(argc == 3);
    void *wrapper = load_client(argv[1]);
    finalize_client();
    assert(dlclose(wrapper) == 0);
    assert(!dlopen(argv[2], RTLD_NOW | RTLD_NOLOAD));

    // At exit, finalize the client after the wrapper's static destructor runs.
    assert(atexit(finalize_client) == 0);
    load_client(argv[1]);
    return 0;
}
""")
    executable = scratch / "shared-wrapper-lifetime"
    run(*cc, f"-I{prefix / 'include'}", probe, "-ldl", "-o", executable, env=env)
    run(
        executable,
        directory / "libplumed.so",
        directory / "libplumedKernel.so",
        env=dict(env, PLUMED_AUTOLOAD="0"),
    )


if os.uname().sysname != "Linux":
    raise SystemExit("This check requires Linux and readelf")

# Do not inherit a build tree or a loader override from the calling environment.
env = os.environ.copy()
for name in (
    "LD_LIBRARY_PATH",
    "LIBRARY_PATH",
    "PLUMED_KERNEL",
    "PLUMED_LOAD_NAMESPACE",
    "LDFLAGS",
):
    env.pop(name, None)
options = [
    "--enable-modules=none:+cltools",
    "--disable-mpi",
    "--disable-openmp",
    "--disable-python",
    "--disable-doc",
    "--disable-libsearch",
    "--disable-static-archive",
    "--disable-dependency-tracking",
    "CXXFLAGS=-O0",
]
with tempfile.TemporaryDirectory(prefix="plumed-rpath-") as temporary:
    scratch = Path(temporary)
    prefix = scratch / "nonstandard"
    a, b = scratch / "a", scratch / "b"
    a.mkdir()
    b.mkdir()
    probe = scratch / "probe.cpp"
    probe.write_text("void probe() {}\n")
    library = scratch / "probe.so"

    # Read the actual substituted linker command, then check the ELF it produces.
    for paths, suffix in (
        ("", ""),
        (":", ""),
        (":::", ""),
        (f":{a}", f":{a}"),
        (f"{a}:", f":{a}"),
        (f"{a}::{b}", f":{a}:{b}"),
        (f"::{a}:::{b}::", f":{a}:{b}"),
    ):
        case_env = dict(env, LIBRARY_PATH=paths)
        run("./configure", f"--prefix={prefix}", *options, env=case_env)
        command = shlex.split(make_variable("LDSHARED"))
        run(*command, "-fPIC", str(probe), "-o", str(library), env=case_env)
        check_tags(library, f"{prefix}/lib{suffix}")
        wrapper_command = shlex.split(make_variable("LDSHARED_WRAPPER"))
        run(*wrapper_command, "-fPIC", probe, "-o", library, env=case_env)
        check_tags(library, f"$ORIGIN:{prefix}/lib{suffix}")

    # A linker defaulting to legacy dtags must still be upgraded to RUNPATH.
    legacy_cxx = scratch / "legacy-cxx"
    legacy_cxx.write_text(
        "#!/bin/sh\nexec "
        + shlex.join(shlex.split(env.get("CXX", "c++")))
        + ' -Wl,--disable-new-dtags "$@"\n'
    )
    legacy_cxx.chmod(0o755)
    run(
        "./configure",
        f"--prefix={prefix}",
        *options,
        f"CXX={legacy_cxx}",
        env=env,
    )
    assert "--enable-new-dtags" in make_variable("LD_MAIN_RUNPATH")
    run(
        *shlex.split(make_variable("LDSHARED")),
        "-fPIC",
        str(probe),
        "-o",
        str(library),
        env=env,
    )
    check_tags(library, f"{prefix}/lib")
    run(
        *shlex.split(make_variable("LDSHARED_WRAPPER")),
        "-fPIC",
        probe,
        "-o",
        library,
        env=env,
    )
    check_tags(library, f"$ORIGIN:{prefix}/lib")

    run("./configure", f"--prefix={prefix}", *options, "--disable-rpath", env=env)
    assert not make_variable("LD_MAIN_RUNPATH")
    run(
        *shlex.split(make_variable("LDSHARED")),
        "-fPIC",
        str(probe),
        "-o",
        str(library),
        env=env,
    )
    assert not tags(library)
    run(
        *shlex.split(make_variable("LDSHARED_WRAPPER")),
        "-fPIC",
        probe,
        "-o",
        library,
        env=env,
    )
    assert not tags(library)

    # Install a real older release at the target prefix before building this tree.
    old = scratch / "old"
    run(
        "git",
        "clone",
        "--quiet",
        "--depth=1",
        "--branch=v2.10.0",
        "https://github.com/plumed/plumed2.git",
        str(old),
        env=env,
    )
    run(
        "./configure",
        f"--prefix={prefix}",
        *options,
        "--enable-rpath",
        # 2.10 does not automatically enable cltools' optional dependencies.
        "--enable-modules=none:+cltools:+molfile:+xdrfile",
        cwd=old,
        env=env,
    )
    run("make", "-j4", cwd=old, env=env)
    run("make", "install", cwd=old, env=env)
    assert run(str(prefix / "bin/plumed"), "info", "--version", env=env) == "2.10"

    run("./configure", f"--prefix={prefix}", *options, env=env)
    run("make", "-j4", env=env)
    version = run("bash", "-c", "source sourceme.sh; plumed info --version", env=env)
    assert version == current_version, version
    # The linked executable must select the new kernel through LD_LIBRARY_PATH,
    # independently of PLUMED_KERNEL (which is used by the runtime wrapper).
    version = run(
        "bash",
        "-c",
        "source sourceme.sh; unset PLUMED_KERNEL; src/lib/plumed info --version",
        env=env,
    )
    assert version == current_version, version
    run("make", "install", env=env)
    cc = shlex.split(make_variable("CC"))
    check_runtime_wrapper(prefix, scratch, env, cc)
    for relative in (
        "bin/plumed",
        "lib/plumed/plumed-runtime",
        "lib/libplumedKernel.so",
    ):
        check_tags(prefix / relative, f"{prefix}/lib")
    check_tags(prefix / "lib/libplumed.so", f"$ORIGIN:{prefix}/lib")
    assert "libplumedKernel" not in run(
        "readelf", "-d", str(prefix / "lib/libplumed.so")
    )
    relocated = scratch / "relocated"
    relocated.mkdir()
    for library in ("libplumed.so", "libplumedKernel.so"):
        shutil.copy2(prefix / "lib" / library, relocated)
    probe_wrapper = """
import ctypes
import sys

wrapper = ctypes.CDLL(sys.argv[1], mode=ctypes.RTLD_GLOBAL)
assert wrapper.plumed_installed() == int(sys.argv[2])
assert hasattr(ctypes.CDLL(None), "plumed_symbol_table") == bool(int(sys.argv[3]))
"""
    wrapper = relocated / "libplumed.so"
    local_env = dict(env, PLUMED_AUTOLOAD="0")
    global_env = dict(local_env, PLUMED_LOAD_NAMESPACE="GLOBAL")
    for probe_env, visible in ((local_env, "0"), (global_env, "1")):
        run(
            sys.executable,
            "-c",
            probe_wrapper,
            wrapper,
            "1",
            visible,
            cwd=scratch,
            env=probe_env,
        )
    (relocated / "libplumedKernel.so").unlink()
    run(
        sys.executable,
        "-c",
        probe_wrapper,
        wrapper,
        "0",
        "0",
        cwd=scratch,
        env=dict(env, PLUMED_AUTOLOAD="0", PLUMED_LOAD_NAMESPACE="LOCAL"),
    )

    # Give two installations distinct answers while retaining the same kernel SONAME.
    marker = scratch / "marker.c"
    marker.write_text("""
static int marker = MARKER;
static void *create(void) { return &marker; }
static void command(void *object, const char *key, const void *value) {
    (void)key;
    *(int *)value = *(int *)object;
}
static void finalize(void *object) { (void)object; }
struct {
    int version;
    struct {
        void *(*create)(void);
        void (*cmd)(void *, const char *, const void *);
        void (*finalize)(void *);
    } functions;
} plumed_symbol_table = {1, {create, command, finalize}};
""")
    for directory, value in ((a, 101), (b, 202)):
        shutil.copy2(wrapper, directory)
        run(
            *cc,
            "-shared",
            "-fPIC",
            "-Wl,-soname,libplumedKernel.so",
            f"-DMARKER={value}",
            marker,
            "-o",
            directory / "libplumedKernel.so",
            env=env,
        )
    check_shared_wrapper_lifetime(prefix, scratch, env, cc, a)
    pair_probe = """
import ctypes as c
from pathlib import Path
import sys

class Plumed(c.Structure):
    _fields_ = [("p", c.c_void_p)]

def open_wrapper(directory):
    scope = getattr(c, "RTLD_" + sys.argv[3])
    wrapper = c.CDLL(str(Path(directory) / "libplumed.so"), mode=scope)
    wrapper.plumed_create.restype = Plumed
    wrapper.plumed_valid.argtypes = [Plumed]
    wrapper.plumed_cmd.argtypes = [Plumed, c.c_char_p, c.c_void_p]
    wrapper.plumed_finalize.argtypes = [Plumed]
    wrapper.plumed_f2c.restype = Plumed
    return wrapper

def check(wrapper, client, expected):
    assert wrapper.plumed_valid(client) == bool(expected)
    if expected:
        marker = c.c_int()
        wrapper.plumed_cmd(client, b"getApiVersion", c.byref(marker))
        assert marker.value == expected, (marker.value, expected)

first = open_wrapper(sys.argv[1])
second = open_wrapper(sys.argv[2])
for wrapper, expected in ((first, 101), (second, int(sys.argv[4]))):
    assert wrapper.plumed_installed() == bool(expected)
    client = wrapper.plumed_create()
    check(wrapper, client, expected)
    wrapper.plumed_finalize(client)
    fortran_client = c.create_string_buffer(32)
    wrapper.plumed_f_create(fortran_client)
    check(wrapper, wrapper.plumed_f2c(fortran_client), expected)
    wrapper.plumed_f_finalize(fortran_client)
"""
    pair_env = dict(env, LD_LIBRARY_PATH=str(a), PLUMED_LOAD_NAMESPACE="LOCAL")
    for scope in ("LOCAL", "GLOBAL"):
        run(sys.executable, "-c", pair_probe, a, b, scope, "202", env=pair_env)
    (b / "libplumedKernel.so").unlink()
    run(sys.executable, "-c", pair_probe, a, b, "GLOBAL", "0", env=pair_env)

    for executable in ("bin/plumed", "lib/plumed/plumed-runtime"):
        version = run(str(prefix / executable), "info", "--version", env=env)
        assert version == current_version, version
    print(
        "RPATH checks passed: path filtering, new dtags, opt-out, installation, "
        "and build-tree precedence over PLUMED 2.10.",
        flush=True,
    )
