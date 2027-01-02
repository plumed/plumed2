#!/usr/bin/env python3
"""Check real configure selection for hyphenated names and legacy expressions."""

import importlib
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from module_selection_utils import (
    default_selection,
    module_headers,
    selected_from_config,
)

source = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(source / "extensions"))
require_shared_hdf5_for_threads = importlib.import_module(
    "features"
).require_shared_hdf5_for_threads

headers = module_headers(source)
default_seeds, default_modules = default_selection(headers)
default_additions = default_modules - default_seeds
with tempfile.TemporaryDirectory(prefix="plumed-configure-modules-") as scratch:
    root = Path(scratch)
    for name in ("configure", "Makefile.conf.in", "sourceme.sh.in", "stamp-h.in"):
        shutil.copy2(source / name, root / name)
    (root / "src/maketools").mkdir(parents=True)
    for name in (
        "module-header",
        "module-header.awk",
        "resolve-modules",
        "resolve-modules.awk",
        "module-selection",
        "find_modules.sh",
        "cuda-flags",
    ):
        shutil.copy2(source / "src/maketools" / name, root / "src/maketools" / name)
    for declaration in (source / "src").glob("*/module.yml"):
        target = root / declaration.relative_to(source)
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(declaration, target)
    for expression, enabled, disabled in (
        ("reset:+isdb-pytorch", {"isdb-pytorch"}, set()),
        ("all:-isdb-pytorch", set(), {"isdb-pytorch"}),
        ("none+ves-isdb", {"ves"}, {"isdb"}),
        ("none:isdb-pytorch:+pytorch", {"isdb-pytorch", "pytorch"}, {"isdb"}),
    ):
        # Fail deliberately after selection, before any compiler/dependency probes.
        result = subprocess.run(
            ["bash", "configure", "--enable-modules=" + expression + ":missing_probe"],
            cwd=root,
            text=True,
            capture_output=True,
            check=False,
            timeout=30,
        )
        assert result.returncode != 0
        assert "module missing_probe which does not exist" in result.stderr, (
            result.stderr
        )
        for name in enabled:
            assert f"Enabling module {name}" in result.stdout, (expression, name)
        for name in disabled:
            assert f"Disabling module {name}" in result.stdout or expression.startswith(
                "none:"
            ), (expression, name)

    # Stop at the compiler probe after real selection/resolution. This exercises
    # configure without requiring libraries, a build, or a full source copy.
    def resolve(expression, *options):
        (root / "Makefile.conf").unlink(missing_ok=True)
        result = subprocess.run(
            [
                "bash",
                "configure",
                "--enable-modules=" + expression,
                *options,
                "CC=false",
                "CXX=false",
            ],
            cwd=root,
            text=True,
            capture_output=True,
            timeout=30,
            check=False,
        )

        # Record the real configure override state immediately before compiler
        # probes. The full native build checks the final AC_SUBST output too.
        snapshot = re.search(
            r"Module overrides: PLUMED_MODULE_ENABLED=(.*?) PLUMED_MODULE_DISABLED=(.*)",
            result.stdout,
        )
        if snapshot:
            (root / "Makefile.conf").write_text(
                f"PLUMED_MODULE_ENABLED={snapshot[1].strip()}\nPLUMED_MODULE_DISABLED={snapshot[2].strip()}\n"
            )
        return result

    for expression, additions in (
        ("none:ves", {"bias", "cltools"}),
        ("none:dimred", {"gridtools", "mapping", "function", "colvar"}),
        ("none:colvar", set()),
        ("none:gpu_cuda_hip", {"cltools", "colvar"}),
        ("none:isdb-pytorch", {"colvar"}),
        ("none:-bias:ves:+bias", {"cltools"}),
        ("none:-bias:-bias:ves:+bias", {"cltools"}),
        ("none:-bias:ves:bias", {"cltools"}),
        ("none:-bias:reset", default_additions),
        ("-bias:none:ves", {"bias", "cltools"}),
        ("none:ves:-ves:-bias", set()),
        ("none:ves:reset", default_additions),
        ("none:ves:none", set()),
        ("none:ves:all", set()),
    ):
        result = resolve(expression)
        assert result.returncode != 0
        assert "compiler cannot create executables" in result.stderr, result.stderr
        warnings = [
            line
            for line in result.stderr.splitlines()
            if "WARNING: enabling module " in line
        ]
        actual = {line.split("enabling module ")[1].split()[0] for line in warnings}
        assert actual == additions, (expression, result.stderr)
        assert len(warnings) == len(additions), (expression, warnings)
        for name in additions:
            assert selected_from_config(root, name, headers)

    for expression, chain in (
        ("none:ves:-bias", "ves -> bias"),
        ("none:-bias:ves", "ves -> bias"),
        ("none:dimred:-colvar", "dimred -> mapping -> colvar"),
        ("none:gpu_cuda_hip:-cltools", "gpu_cuda_hip -> cltools"),
        ("none:gpu_cuda_hip:-colvar", "gpu_cuda_hip -> colvar"),
    ):
        result = resolve(expression)
        assert result.returncode != 0
        assert chain in result.stderr and "explicitly disabled" in result.stderr, (
            result.stderr
        )
        assert "WARNING: enabling module" not in result.stderr, result.stderr
        # No partial automatic additions on a conflict.
        assert not (root / "Makefile.conf").exists()

    # Broad selection considers special toolchains before probing availability.
    extension_only = root / "src/extension_probe/module.yml"
    extension_only.parent.mkdir()
    extension_only.write_text("type: default-off\nuse: []\nplacement: extension\n")
    headers["extension_probe"] = {"type": "default-off", "use": []}
    for expression, enabled in (
        ("reset", True),
        ("all", True),
        ("gpu_cuda_hip:all", True),
        ("all:+gpu_cuda_hip", True),
        ("none:+gpu_cuda_hip", True),
        ("none:+gpu_cuda_hip:-gpu_cuda_hip", False),
    ):
        result = resolve(expression)
        assert "compiler cannot create executables" in result.stderr, result.stderr
        assert selected_from_config(root, "gpu_cuda_hip", headers) == enabled
        assert selected_from_config(root, "extension_probe", headers) == (
            "all" in expression
        )
        if enabled:
            assert selected_from_config(root, "cltools", headers)
    extension_only.unlink()
    extension_only.parent.rmdir()
    del headers["extension_probe"]

    # The resolved override state, rather than obsolete .on/.off markers, must
    # drive both CUDA and HIP compiler discovery. No GPU compiler is needed:
    # configure must reach and diagnose the explicitly missing compiler.
    (root / "src/gpu_cuda_hip.off").touch()
    for variable, option in (("NVCC", []), ("HIPCC", ["--enable-hip"])):
        missing = str(root / ("missing-" + variable.lower()))
        result = subprocess.run(
            [
                "bash",
                "configure",
                "--enable-modules=none:+gpu_cuda_hip",
                "--with-module-placement=gpu_cuda_hip=kernel",
                "--disable-mpi",
                "--disable-openmp",
                "--disable-doc",
                "--disable-python",
                "--disable-libsearch",
                *option,
                variable + "=" + missing,
            ],
            cwd=root,
            text=True,
            capture_output=True,
            timeout=120,
            check=False,
        )
        assert result.returncode != 0
        expected = (
            "--enable-hip=yes requires a usable HIP compiler and runtime"
            if variable == "HIPCC"
            else "requested gpu_cuda_hip needs CUDA-or-HIP-compiler-and-runtime"
        )
        assert expected in result.stderr, result.stdout + result.stderr
    (root / "src/gpu_cuda_hip.off").unlink()

    # A missing capability is tolerable for defaults and broad selection.
    # A request by name must either provide the functionality or fail.
    for expression, success in (
        ("reset", True),
        ("all", True),
        ("none:+fourier", False),
    ):
        result = subprocess.run(
            [
                "bash",
                "configure",
                "--enable-modules=" + expression,
                "--disable-fftw",
                "--disable-boost_serialization",
                "--disable-mpi",
                "--disable-openmp",
                "--disable-python",
                "--disable-doc",
            ],
            env=dict(
                os.environ, PKG_CONFIG_PATH="", PKG_CONFIG_LIBDIR=str(root / "empty")
            ),
            cwd=root,
            text=True,
            capture_output=True,
            timeout=120,
            check=False,
        )
        if success:
            assert result.returncode == 0, result.stdout + result.stderr
            assert "Skipping module fourier: fourier needs FFTW" in result.stdout
            assert not selected_from_config(root, "fourier", headers)
            assert (
                "Python embedding unavailable: Python support is disabled"
                in result.stdout
            )
            assert not selected_from_config(root, "pycv", headers)
            assert "skipping the kenref module" in result.stdout
            assert not (root / "kenref-deps").exists()
        else:
            assert result.returncode != 0
            assert "requested fourier needs FFTW" in result.stderr, result.stderr

    # A static build uses the available dependency directly in the kernel.
    # Its automatically added flags must not survive in the kernel.
    fftw = root / "fftw-fixture"
    fftw.mkdir()
    (fftw / "fftw3.h").write_text("void fftw_execute(void);\n")
    (fftw / "fftw.c").write_text("void fftw_execute(void) {}\n")
    subprocess.run(
        [*shlex.split(os.environ.get("CC", "cc")), "-c", "fftw.c"],
        cwd=fftw,
        check=True,
    )
    subprocess.run(["ar", "rcs", "libfftw3.a", "fftw.o"], cwd=fftw, check=True)
    fftw_configure = [
        "bash",
        "configure",
        "--disable-boost_serialization",
        "--disable-mpi",
        "--disable-openmp",
        "--disable-python",
        "--disable-doc",
        f"CPPFLAGS=-I{fftw}",
        f"LDFLAGS=-L{fftw}",
    ]
    fftw_env = dict(
        os.environ, PKG_CONFIG_PATH="", PKG_CONFIG_LIBDIR=str(root / "empty")
    )
    result = subprocess.run(
        [*fftw_configure, "--disable-shared"],
        env=fftw_env,
        cwd=root,
        text=True,
        capture_output=True,
        check=False,
        timeout=120,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert "checking for library containing fftw_execute... -lfftw3" in result.stdout
    assert selected_from_config(root, "fourier", headers)
    config = (root / "Makefile.conf").read_text()
    assert "__PLUMED_HAS_FFTW" in config
    assert "-lfftw3" in config
    assert "PLUMED_NATIVE_EXTENSIONS=\n" in config
    result = subprocess.run(
        [*fftw_configure, "--disable-shared", "--enable-modules=+fourier"],
        env=fftw_env,
        cwd=root,
        text=True,
        capture_output=True,
        check=False,
        timeout=120,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert selected_from_config(root, "fourier", headers)

    for opts, succeeds in (
        (["--disable-dlopen"], True),
        (
            [
                "--disable-dlopen",
                "--enable-modules=+fourier",
                "--with-module-placement=fourier=extension",
            ],
            False,
        ),
    ):
        result = subprocess.run(
            [*fftw_configure, *opts],
            env=fftw_env,
            cwd=root,
            text=True,
            capture_output=True,
            check=False,
            timeout=120,
        )
        assert (result.returncode == 0) == succeeds, result.stdout + result.stderr
        if succeeds:
            assert selected_from_config(root, "fourier", headers)
            assert "PLUMED_NATIVE_EXTENSIONS=\n" in (root / "Makefile.conf").read_text()
        else:
            assert (
                "fourier" in result.stderr and "shared-library-support" in result.stderr
            )

    old_python = root / "python37"
    old_python.write_text(
        "#!/usr/bin/env python3\nimport sys\nfrom types import SimpleNamespace\n"
        "sys.version_info = SimpleNamespace(major=3, minor=7)\n"
        "exec(sys.argv[2])\n"
    )
    old_python.chmod(0o755)
    result = subprocess.run(
        [*fftw_configure, f"EXTENSION_PYTHON={old_python}"],
        env=fftw_env,
        cwd=root,
        text=True,
        capture_output=True,
        check=False,
        timeout=120,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert "Skipping module fourier: fourier needs Python-3.8-or-newer" in result.stdout
    assert not selected_from_config(root, "fourier", headers)

    # A working libhdf5 probe still needs a usable table provider.
    hdf5 = root / "hdf5-fixture"
    hdf5.mkdir()
    (hdf5 / "hdf5.h").write_text(
        'extern "C" int H5get_libversion(unsigned*, unsigned*, unsigned*);\n'
    )
    (hdf5 / "hdf5.c").write_text(
        "int vendor_codec(void);\n"
        "int H5get_libversion(unsigned* a, unsigned* b, unsigned* c) {\n"
        "    return vendor_codec();\n"
        "}\n"
        "int H5Fopen(void) { return vendor_codec(); }\n"
    )
    (hdf5 / "codec.c").write_text("int vendor_codec(void) { return 0; }\n")
    cc = shlex.split(os.environ.get("CC", "cc"))
    subprocess.run(
        [*cc, "-fPIC", "-c", "hdf5.c", "codec.c"],
        cwd=hdf5,
        check=True,
    )
    codec_library = hdf5 / "libvendor-codec.a"
    subprocess.run(["ar", "rcs", codec_library, hdf5 / "codec.o"], check=True)
    subprocess.run(["ar", "rcs", hdf5 / "libhdf5.a", hdf5 / "hdf5.o"], check=True)
    hdf5_configure = [
        "bash",
        "configure",
        "--enable-modules=none",
        "--disable-mpi",
        "--disable-openmp",
        "--disable-python",
        "--disable-doc",
        f"CPPFLAGS=-I{hdf5}",
    ]
    for placement in ([], ["--with-module-placement=hdf5=kernel"]):
        result = subprocess.run(
            [
                *hdf5_configure,
                "--enable-libhdf5",
                f"LDFLAGS=-L{hdf5}",
                f"LIBS={codec_library}",
                "EXTENSION_PYTHON=false",
                *placement,
            ],
            env=fftw_env,
            cwd=root,
            text=True,
            capture_output=True,
            check=False,
            timeout=120,
        )
        if placement:
            assert result.returncode == 0, result.stdout + result.stderr
            assert selected_from_config(root, "hdf5", headers)
            assert "__PLUMED_HAS_LIBHDF5" in (root / "Makefile.conf").read_text()
        else:
            assert result.returncode != 0, result.stdout
            assert "requested hdf5 needs Python-3.8-or-newer" in result.stderr, (
                result.stdout + result.stderr
            )

    # Preserve the codec when configure finds the static HDF5 library, and
    # preserve both paths when the user gives the full link specification.
    vendor_hdf5 = hdf5 / "libvendor-hdf5.a"
    cases = (
        (
            [f"LDFLAGS=-L{hdf5}", f"LIBS={codec_library}"],
            "checking libhdf5 with -lhdf5... yes",
            "-lhdf5",
        ),
        (
            [f"LIBS={vendor_hdf5} {codec_library}"],
            "checking libhdf5 without extra libs... yes",
            str(vendor_hdf5),
        ),
    )
    for options, probe, library in cases:
        if library == str(vendor_hdf5):
            (hdf5 / "libhdf5.a").rename(vendor_hdf5)
        result = subprocess.run(
            [
                *hdf5_configure,
                "--enable-libhdf5",
                f"EXTENSION_PYTHON={sys.executable}",
                *options,
            ],
            env=fftw_env,
            cwd=root,
            text=True,
            capture_output=True,
            check=False,
            timeout=120,
        )
        assert result.returncode == 0, result.stdout + result.stderr
        assert probe in result.stdout
        config = (root / "Makefile.conf").read_text().splitlines()
        native_modules = next(
            line for line in config if line.startswith("PLUMED_NATIVE_EXTENSIONS=")
        )
        assert native_modules.partition("=")[2].split() == ["hdf5"]
        hdf5_flags = next(line for line in config if line.startswith("HDF5_LIBS="))
        flags = shlex.split(hdf5_flags.partition("=")[2])
        assert flags.index(library) < flags.index(str(codec_library))

    # A thread-safe runtime must remain in a separate native image.
    soext = "dylib" if sys.platform == "darwin" else "so"
    shared = "-dynamiclib" if soext == "dylib" else "-shared"
    hdf5_shared = hdf5 / f"libmockhdf5.{soext}"
    subprocess.run(
        [*cc, shared, hdf5 / "hdf5.o", codec_library, "-o", hdf5_shared], check=True
    )
    consumer = hdf5 / "consumer.c"
    consumer.write_text(
        "int H5Fopen(void);\nint read_table(void) { return H5Fopen(); }\n"
    )
    embedded = hdf5 / f"embedded.{soext}"
    separate = hdf5 / f"separate.{soext}"
    subprocess.run(
        [*cc, "-fPIC", shared, consumer, vendor_hdf5, codec_library, "-o", embedded],
        check=True,
    )
    subprocess.run(
        [*cc, "-fPIC", shared, consumer, hdf5_shared, "-o", separate], check=True
    )
    hdf5_header = hdf5 / "hdf5.h"
    compiler_flags = [*cc, f"-I{hdf5}"]
    require_shared_hdf5_for_threads(embedded, compiler_flags, soext)
    hdf5_header.write_text(hdf5_header.read_text() + "#define H5_HAVE_THREADSAFE 1\n")
    require_shared_hdf5_for_threads(separate, compiler_flags, soext)
    try:
        require_shared_hdf5_for_threads(embedded, compiler_flags, soext)
    except SystemExit as error:
        assert "requires a shared HDF5 library" in str(error)
    else:
        raise AssertionError("an embedded thread-safe HDF5 runtime was accepted")

    # Valid-looking metadata and interface files are insufficient when the
    # installed library cannot resolve the bootstrap symbol.
    fake_include = root / "kenref-probe-include"
    (fake_include / "core").mkdir(parents=True)
    (fake_include / "core/ModelRegistry.h").write_text(
        "namespace kenref { void bootstrapModels(); }\n"
    )
    for name in ("KEnRefBias.h", "KEnRefBias_setup.cpp"):
        (fake_include / name).touch()
    fake_pkgconfig = root / "kenref-probe-pkgconfig"
    fake_pkgconfig.mkdir()
    for name in ("kenref_and_eigen3", "kenref_plumed_and_eigen3"):
        libraries = (
            "-lplumed_missing_kenref_fixture" if name == "kenref_and_eigen3" else ""
        )
        (fake_pkgconfig / (name + ".pc")).write_text(
            f"Name: {name}\nDescription: KEnRef probe fixture\nVersion: 2.0.0\n"
            f"Cflags: -I{fake_include}\nLibs: {libraries}\n"
        )

    def configure_kenref(*selection):
        return subprocess.run(
            [
                "bash",
                "configure",
                *selection,
                "--disable-mpi",
                "--disable-openmp",
                "--disable-python",
                "--disable-doc",
            ],
            env=dict(
                os.environ, PKG_CONFIG_PATH="", PKG_CONFIG_LIBDIR=str(fake_pkgconfig)
            ),
            cwd=root,
            text=True,
            capture_output=True,
            check=False,
            timeout=120,
        )

    for selection, success in (
        ((), True),
        (("--enable-modules=all",), True),
        (("--enable-modules=none:+kenref",), False),
    ):
        result = configure_kenref(*selection)
        assert (result.returncode == 0) == success, result.stdout + result.stderr
        assert (
            "whether kenref_and_eigen3 links with the exported PLUMED interface... no"
            in result.stdout
        )
        assert not (root / "kenref-deps").exists()
        if success:
            assert not selected_from_config(root, "kenref", headers)
            assert (
                "-lplumed_missing_kenref_fixture"
                not in (root / "Makefile.conf").read_text()
            )
        else:
            assert "installed kenref_core is unusable" in result.stderr

    # A usable installed library enables the default extension without
    # contributing KEnRef to the kernel link or fetching any code.
    core_source = root / "kenref_probe.cpp"
    core_source.write_text("namespace kenref { void bootstrapModels() {} }\n")
    core_object = core_source.with_suffix(".o")
    subprocess.run(
        [
            *shlex.split(os.environ.get("CXX", "c++")),
            "-c",
            core_source,
            "-o",
            core_object,
        ],
        check=True,
    )
    subprocess.run(
        ["ar", "cr", root / "libplumed_kenref_fixture.a", core_object], check=True
    )
    core_pc = fake_pkgconfig / "kenref_and_eigen3.pc"
    core_pc.write_text(
        core_pc.read_text().replace(
            "-lplumed_missing_kenref_fixture", f"-L{root} -lplumed_kenref_fixture"
        )
    )
    result = configure_kenref("--enable-kenref=auto")
    assert result.returncode == 0, result.stdout + result.stderr
    configuration = (root / "Makefile.conf").read_text()
    assert (
        "kenref"
        in re.search(r"^PLUMED_NATIVE_EXTENSIONS=(.*)$", configuration, re.M)[1].split()
    )
    assert (
        "plumed_kenref_fixture"
        not in re.search(r"^DYNAMIC_LIBS=(.*)$", configuration, re.M)[1]
    )
    assert not (root / "kenref-deps").exists()
    for exclude in ("--enable-modules=-kenref", "--disable-kenref"):
        result = configure_kenref(exclude)
        assert result.returncode == 0, result.stdout + result.stderr
        assert "links with the exported PLUMED interface" not in result.stdout
        assert (
            "kenref"
            not in re.search(
                r"^PLUMED_NATIVE_EXTENSIONS=(.*)$",
                (root / "Makefile.conf").read_text(),
                re.M,
            )[1].split()
        )

    for expression, expected in (("reset", 0), ("none:+pycv", 1)):
        result = subprocess.run(
            [
                "bash",
                "configure",
                "--enable-modules=" + expression,
                "--enable-python=auto",
                "--disable-mpi",
                "--disable-openmp",
                "--disable-doc",
                f"PYTHON_BIN={root / 'missing-python'}",
            ],
            cwd=root,
            text=True,
            capture_output=True,
            timeout=120,
            check=False,
        )
        assert result.returncode == expected, result.stdout + result.stderr
        assert (
            "Python embedding unavailable: Python interpreter not found"
            in result.stdout
        )
        if expected == 0:
            assert not selected_from_config(root, "pycv", headers)
        else:
            assert "requested pycv needs PYTHON_EMBED" in result.stderr

    result = resolve("none", "--enable-kenref")
    assert "compiler cannot create executables" in result.stderr, result.stderr
    assert selected_from_config(root, "kenref", headers)
    assert selected_from_config(root, "bias", headers)
    assert "enabling module bias required by kenref -> bias" in result.stderr
    result = resolve("none:-bias", "--enable-kenref")
    assert "kenref -> bias" in result.stderr and "explicitly disabled" in result.stderr
    result = resolve("none:-kenref", "--enable-kenref")
    assert "kenref is explicitly disabled" in result.stderr
    result = resolve("none:+kenref", "--disable-kenref")
    assert "requested kenref is explicitly disabled" in result.stderr
    result = resolve("none", "--enable-external-gemmi", "--disable-system-gemmi")
    assert "conflicting values for --enable-external-gemmi" in result.stderr
    result = resolve(
        "none", "--enable-external-gemmi=auto", "--enable-system-gemmi=auto"
    )
    assert "compiler cannot create executables" in result.stderr, result.stderr
    result = resolve("none", "--enable-mpi", "--enable-thread-mpi")
    assert "--enable-thread-mpi=yes conflicts with --enable-mpi=yes" in result.stderr

    # A missing dlfcn.h is fatal only when dlopen was required. Disabling
    # both loader probes must leave the header check entirely unexecuted.
    for mode, status in (("auto", 0), ("yes", 1), ("no", 0)):
        result = subprocess.run(
            [
                "bash",
                "configure",
                "--enable-modules=none",
                "--disable-mpi",
                "--disable-openmp",
                "--disable-doc",
                "--disable-python",
                "--disable-dladdr",
                "--disable-rtld_default",
                f"--enable-dlopen={mode}",
            ],
            env=dict(os.environ, ac_cv_header_dlfcn_h="no"),
            cwd=root,
            text=True,
            capture_output=True,
            check=False,
            timeout=120,
        )
        assert result.returncode == status, result.stdout + result.stderr
        assert ("checking for dlfcn.h" in result.stdout) == (mode != "no")
        assert "checking for dladdr" not in result.stdout
        if mode == "yes":
            assert "requires a usable dlopen function" in result.stderr

    # Unknown dependencies must not silently disappear as config support does.
    declaration = root / "src/colvar/module.yml"
    original = declaration.read_text()
    declaration.write_text(
        original.replace("use: [core, tools]", "use: [missing_module]")
    )
    result = resolve("none:colvar")
    assert "colvar -> missing_module: unknown module" in result.stderr, result.stderr
    declaration.write_text(original)

    # A feature probe dropping a dependency must fail the final guard, rather
    # than re-enabling an unavailable module. The reduced fixture needs no build.
    resolve("none:ves")
    settings = dict(
        line.split("=", 1) for line in (root / "Makefile.conf").read_text().splitlines()
    )
    settings["PLUMED_MODULE_ENABLED"] = " ".join(
        name for name in settings["PLUMED_MODULE_ENABLED"].split() if name != "bias"
    )
    settings["PLUMED_MODULE_DISABLED"] += " bias"
    (root / "Makefile.conf").write_text(
        "\n".join(f"{key}={value}" for key, value in settings.items()) + "\n"
    )
    result = subprocess.run(
        [
            "src/maketools/resolve-modules",
            "src",
            settings["PLUMED_MODULE_ENABLED"],
            settings["PLUMED_MODULE_DISABLED"],
            "",
            "check",
        ],
        cwd=root,
        text=True,
        capture_output=True,
        timeout=30,
        check=False,
    )
    assert result.returncode != 0
    assert (
        "ves -> bias" in result.stderr
        and "unavailable after feature checks" in result.stderr
    )
    assert not selected_from_config(root, "bias", headers)

    # The Make links guard must propagate a dependency-check failure.
    (root / "src/maketools/make.module").write_text(
        (source / "src/maketools/make.module").read_text()
    )
    (root / "src/maketools/make.rules").touch()
    for name in ("check_module.sh", "makelinks.sh"):
        shutil.copy2(source / "src/maketools" / name, root / "src/maketools" / name)
    (root / "src/ves/Makefile").write_text("include ../maketools/make.module\n")
    result = subprocess.run(
        ["make", "links"],
        cwd=root / "src/ves",
        text=True,
        capture_output=True,
        timeout=30,
        check=False,
    )
    assert result.returncode != 0, result.stdout + result.stderr
    assert "depends on bias" in result.stdout
    assert not (root / "src/ves/bias").exists()

    # Simulate pulling new modules and changed defaults, without reconfiguring.
    resolve("none:colvar")
    configuration = root / "Makefile.conf"
    saved = configuration.read_bytes()
    for name, kind in (("later_on", "default-on"), ("later_off", "default-off")):
        declaration = root / "src" / name / "module.yml"
        declaration.parent.mkdir()
        declaration.write_text(f"type: {kind}\nuse: [core, tools]\n")
    # The old handwritten marker mechanism must have no effect.
    (root / "src/later_on.off").touch()
    (root / "src/later_off.on").touch()

    def selected():
        return set(
            subprocess.check_output(
                ["src/maketools/find_modules.sh"], cwd=root, text=True
            ).split()
        )

    assert "later_on" in selected() and "later_off" not in selected()
    declaration = root / "src/later_off/module.yml"
    declaration.write_text("type: default-on\nuse: [core, tools]\n")
    assert "later_off" in selected()
    gated = root / "src/later_checked/module.yml"
    gated.parent.mkdir()
    gated.write_text("type: default-on\nuse: [core, tools]\nrequires: [FFTW]\n")
    assert "later_checked" not in selected()
    assert configuration.read_bytes() == saved

    # Exercise the actual kernel Makefile's discovery using the unchanged config.
    (root / "src/lib").mkdir()
    shutil.copy2(source / "src/lib/Makefile", root / "src/lib/Makefile")
    (root / "src/lib/selection.mk").write_text(
        "print-selection:\n\t@echo $(KERNEL_MODULES)\n"
    )
    result = subprocess.run(
        ["make", "-s", "-f", "Makefile", "-f", "selection.mk", "print-selection"],
        cwd=root / "src/lib",
        text=True,
        capture_output=True,
        check=False,
        timeout=30,
    )
    assert result.returncode == 0, result.stderr
    assert (
        "../later_on" in result.stdout.split()
        and "../later_off" in result.stdout.split()
    )

    for text in (
        "PLUMED_MODULE_ENABLED=\n",
        "PLUMED_MODULE_ENABLED=\nPLUMED_MODULE_ENABLED=alpha\nPLUMED_MODULE_DISABLED=\n",
        "PLUMED_MODULE_ENABLED=alpha\nPLUMED_MODULE_DISABLED=alpha\n",
        "PLUMED_MODULE_ENABLED=$(touch sentinel)\nPLUMED_MODULE_DISABLED=\n",
    ):
        configuration.write_text(text)
        result = subprocess.run(
            ["src/maketools/find_modules.sh"],
            cwd=root,
            text=True,
            capture_output=True,
            check=False,
            timeout=30,
        )
        assert result.returncode != 0, text
        assert not (root / "sentinel").exists()
    configuration.write_bytes(saved)
    expected = selected()
    configuration.write_bytes(saved + b"ENABLED=unrelated\nDISABLED=core\n")
    assert selected() == expected  # Generic Make variables must not collide.
    configuration.write_bytes(saved)

    obsolete = root / "src/legacy-module/module.type"
    obsolete.parent.mkdir()
    obsolete.write_text("default-on\n")
    result = subprocess.run(
        ["bash", "configure", "--enable-modules=reset"],
        cwd=root,
        text=True,
        capture_output=True,
        timeout=30,
        check=False,
    )
    assert result.returncode != 0
    assert "module.type is obsolete, use module.yml" in result.stderr, result.stderr
print("Policy-aware configure selection, dependencies and diagnostics passed")
