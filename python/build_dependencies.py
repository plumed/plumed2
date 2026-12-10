"""Build the libraries linked in the PLUMED kernel of the Python wheels.

zlib, HDF5 and chemfiles are built as static libraries (position independent
code) and installed in one prefix, which build_backend.py uses when the
environment variable PLUMED_DEPENDENCIES is set to it:

    python build_dependencies.py /path/to/prefix

The libraries are linked statically and their symbols are not exported by the
kernel, so they do not clash with other copies loaded in the same process
(e.g. the HDF5 of h5py). Their licenses are copied to <prefix>/licenses.
cibuildwheel runs this script once per platform (before-all in pyproject.toml).
On Windows the libraries use the static C runtime (/MT), as the kernel.
"""

from __future__ import annotations

import argparse
import hashlib
import os
import re
import shlex
import shutil
import struct
import subprocess
import sys
import sysconfig
import tarfile
import tempfile
import time
import urllib.request
from pathlib import Path

# name, version, url, sha256 (of the release archives)
LIBRARIES = {
    "zlib": (
        "1.3.1",
        "https://github.com/madler/zlib/releases/download/v1.3.1/zlib-1.3.1.tar.gz",
        "9a93b2b7dfdac77ceba5a558a580e74667dd6fede4585b91eefb60f03b72df23",
    ),
    "hdf5": (
        "1.14.6",
        "https://github.com/HDFGroup/hdf5/releases/download/hdf5_1.14.6/hdf5-1.14.6.tar.gz",
        "e4defbac30f50d64e1556374aa49e574417c9e72c6b1de7a4ff88c4b1bea6e9b",
    ),
    "chemfiles": (
        "0.10.4",
        "https://github.com/chemfiles/chemfiles/releases/download/0.10.4/chemfiles-0.10.4.tar.gz",
        "b8232ddaae2953538274982838aa6c2df87d300f7e2f80e92c171581e06325ba",
    ),
}

WINDOWS = sys.platform == "win32"
HDF5_CHEMFILES_ARCHIVES = ("libchemfiles.a", "libhdf5.a")
UNIX_ARCHIVES = (*HDF5_CHEMFILES_ARCHIVES, "libz.a")


def private_link_libraries(
    prefix: Path, archives: tuple[str, ...] = UNIX_ARCHIVES
) -> list[str]:
    """Libraries for the configure/make builds of the private kernel."""
    libraries = [str(prefix / "lib" / name) for name in archives]
    if sys.platform == "darwin":
        return [f"-Wl,-load_hidden,{library}" for library in libraries]
    return [*libraries, "-ldl", "-lm"]


def configure_private_kernel(
    source: Path, archives: tuple[str, ...] = UNIX_ARCHIVES
) -> None:
    """Append private-library visibility flags to the configured kernel flags."""
    # Archive visibility alone misses Chemfiles C++ definitions (such as
    # exception RTTI) emitted by PLUMED's own translation units.
    symbols = source / "private-kernel.symbols"
    if sys.platform == "darwin":
        symbols.write_text("__Z*9chemfiles*\n")
        flags = [f"-Wl,-unexported_symbols_list,{symbols}"]
    else:
        symbols.write_text("{ local: _Z*9chemfiles*; };\n")
        flags = [
            f"-Wl,--exclude-libs,{':'.join(archives)}",
            f"-Wl,--version-script,{symbols}",
        ]
    with (source / "Makefile.conf").open("a") as configuration:
        configuration.write(f"\nKERNEL_LDFLAGS += {shlex.join(flags)}\n")


def audit_private_exports(
    kernel: Path,
    source: Path,
    dependencies: Path,
    archives: tuple[str, ...] = UNIX_ARCHIVES,
) -> None:
    """Audit the linked kernel before packaging on both build systems."""
    if WINDOWS:
        definition = source / "cmake-msvc" / "plumedKernel.def"
        expected = {
            entry.split()[0]
            for entry in definition.read_text().split("EXPORTS\n", 1)[1].splitlines()
            if entry.strip()
        }
        defined_count, exported = _windows_exports(kernel)
        if exported != expected or defined_count != len(expected):
            raise RuntimeError(
                f"Unexpected kernel DLL exports ({defined_count} entries): "
                f"extra {sorted(exported - expected)[:12]}, missing {sorted(expected - exported)}"
            )
        print(f"Windows kernel export audit passed for {defined_count} API symbols.")
        return

    macos = sys.platform == "darwin"
    nm = shlex.split(os.environ.get("NM", "nm"))

    def symbols(path: Path, shared: bool = False) -> set[str]:
        if macos:
            return set(
                subprocess.check_output([*nm, "-gjU", path], text=True).splitlines()
            )
        # Older GNU nm in manylinux2014 has POSIX output but no -j option.
        args = ["-g", "--defined-only", "-P"]
        if shared:
            args.insert(0, "-D")
        lines = subprocess.check_output([*nm, *args, path], text=True).splitlines()
        return {
            line.split(maxsplit=1)[0].split("@", 1)[0]
            for line in lines
            if line.strip() and not line.rstrip().endswith(":")
        }

    exported = symbols(kernel, shared=True)
    private = set().union(*(symbols(dependencies / "lib" / name) for name in archives))
    leaks = exported & private
    if leaks:
        # Compilers can emit the same standard library templates in both the
        # archives and PLUMED. Require a matching definition in PLUMED itself.
        plumed = symbols(source / "src/lib/install/kernel.o")
        leaks -= {
            name
            for name in leaks & plumed
            if re.match(r"^_+Z(?:St|(?:N|ZN|T[IS]N?)(?:St|9__gnu_cxx))", name)
        }
    # Chemfiles RTTI can also originate in PLUMED's own translation units.
    leaks |= {symbol for symbol in exported if re.search(r"^_+Z\S*9chemfiles", symbol)}
    if leaks:
        raise RuntimeError("Private I/O exports: " + ", ".join(sorted(leaks)))
    print(f"Private export audit passed for {', '.join(archives)}.")


def _windows_exports(kernel: Path) -> tuple[int, set[str]]:
    """Read the export directory of the Windows x64 kernel (PE32+)."""
    data = kernel.read_bytes()
    pe = struct.unpack_from("<I", data, 0x3C)[0]
    optional = pe + 24
    if (
        data[pe : pe + 4] != b"PE\0\0"
        or struct.unpack_from("<H", data, optional)[0] != 0x20B
    ):
        raise ValueError(f"{kernel} is not a PE32+ DLL")
    (sections,) = struct.unpack_from("<H", data, pe + 6)
    (optional_size,) = struct.unpack_from("<H", data, pe + 20)
    section_table = optional + optional_size

    def offset(rva: int) -> int:
        for index in range(sections):
            size, start, raw_size, file_offset = struct.unpack_from(
                "<IIII", data, section_table + 40 * index + 8
            )
            if start <= rva < start + max(size, raw_size):
                return file_offset + rva - start
        raise ValueError(f"Export address {rva:#x} is outside the sections of {kernel}")

    (export_rva,) = struct.unpack_from("<I", data, optional + 112)
    if not export_rva:
        return 0, set()
    directory = offset(export_rva)
    functions, names, _, name_table_rva = struct.unpack_from(
        "<IIII", data, directory + 20
    )
    name_table = offset(name_table_rva)
    exported = set()
    for (name_rva,) in struct.iter_unpack(
        "<I", data[name_table : name_table + 4 * names]
    ):
        start = offset(name_rva)
        exported.add(data[start : data.index(b"\0", start)].decode("ascii"))
    return functions, exported


def run(command: list[str], cwd: Path) -> None:
    print("+", " ".join(command), flush=True)
    subprocess.run(command, cwd=cwd, check=True)


def download(url: str, sha256: str, destination: Path) -> Path:
    archive = destination / url.rsplit("/", 1)[1]
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=120) as response:
                archive.write_bytes(response.read())
            break
        except OSError as error:
            if attempt == 3:
                raise
            print(f"download of {url} failed ({error}), retrying", flush=True)
            time.sleep(10 * (attempt + 1))
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    if digest != sha256:
        raise RuntimeError(f"wrong checksum for {url}: {digest}")
    return archive


def extract(archive: Path, destination: Path) -> Path:
    """Extract an archive with one top directory in destination, return it."""
    destination.mkdir()
    with tarfile.open(archive) as tar:
        # the "data" filter (Python 3.12, and 3.11.4 or later) refuses absolute
        # paths, ".." and links that point outside the destination
        tar.extractall(destination, filter="data")
    (top,) = [path for path in destination.iterdir() if path.is_dir()]
    return top


def cmake_build(
    cmake: str,
    source: Path,
    build: Path,
    prefix: Path,
    options: list[str],
    after_configure=None,
) -> None:
    common = [
        "-DCMAKE_BUILD_TYPE=Release",
        f"-DCMAKE_INSTALL_PREFIX={prefix}",
        f"-DCMAKE_PREFIX_PATH={prefix}",
        "-DCMAKE_INSTALL_LIBDIR=lib",
        "-DCMAKE_POSITION_INDEPENDENT_CODE=ON",
        "-DBUILD_SHARED_LIBS=OFF",
        # chemfiles asks for an old CMake, refused by CMake 4 without this
        "-DCMAKE_POLICY_VERSION_MINIMUM=3.5",
    ]
    if sys.platform == "darwin" and os.environ.get("MACOSX_DEPLOYMENT_TARGET"):
        common.append(
            f"-DCMAKE_OSX_DEPLOYMENT_TARGET={os.environ['MACOSX_DEPLOYMENT_TARGET']}"
        )
    if WINDOWS:
        common += [
            "-DCMAKE_MSVC_RUNTIME_LIBRARY=MultiThreaded",
            # CMAKE_MSVC_RUNTIME_LIBRARY is ignored by projects with an old policy
            "-DCMAKE_POLICY_DEFAULT_CMP0091=NEW",
        ]
    jobs = str(max(1, min(4, os.cpu_count() or 1)))
    run(
        [cmake, "-S", str(source), "-B", str(build), *common, *options],
        cwd=build.parent,
    )
    if after_configure:
        after_configure(build)
    run(
        [cmake, "--build", str(build), "--config", "Release", "--parallel", jobs],
        cwd=build.parent,
    )
    run([cmake, "--install", str(build), "--config", "Release"], cwd=build.parent)


def zlib_cmake_options(prefix: Path, zlib_prefix: Path | None) -> list[str]:
    if zlib_prefix is None:
        zlib_prefix = prefix
        library = "zlibstatic.lib" if WINDOWS else "libz.a"
    else:
        library = "libz.dylib" if sys.platform == "darwin" else "libz.so"
    return [
        f"-DZLIB_INCLUDE_DIR={zlib_prefix / 'include'}",
        f"-DZLIB_LIBRARY={zlib_prefix / 'lib' / library}",
    ]


def build_zlib(cmake: str, source: Path, build: Path, prefix: Path) -> None:
    cmake_build(cmake, source, build, prefix, [])
    # zlib 1.3.1 builds also the shared library: remove it, so that only the
    # static one can be found
    for pattern in ("libz.so*", "libz.*dylib", "zlib.lib", "zlib*.dll"):
        for directory in (prefix / "lib", prefix / "bin"):
            for path in directory.glob(pattern):
                path.unlink()


def build_hdf5(
    cmake: str,
    source: Path,
    build: Path,
    prefix: Path,
    *,
    zlib_prefix: Path | None = None,
) -> None:
    # HDF5 can load a VOL plugin during initialization, before its public
    # plugin API can change the mask. Disable dynamic loading before the
    # private library starts and prevent later calls from enabling it.
    plugin_source = source / "src/H5PLint.c"
    code = plugin_source.read_bytes()
    for original, patched in (
        (
            b"static unsigned int H5PL_plugin_control_mask_g = H5PL_ALL_PLUGIN;",
            b"static unsigned int H5PL_plugin_control_mask_g = 0;",
        ),
        (
            b"static bool H5PL_allow_plugins_g = true;",
            b"static bool H5PL_allow_plugins_g = false;",
        ),
    ):
        original_count = code.count(original)
        patched_count = code.count(patched)
        if original_count == 1 and patched_count == 0:
            code = code.replace(original, patched, 1)
        elif original_count != 0 or patched_count != 1:
            raise RuntimeError(f"Unexpected HDF5 plugin settings in {plugin_source}")
    plugin_source.write_bytes(code)

    # Not thread safe (not available for static libraries on Windows): the
    # kernel serializes its HDF5 calls (see src/tools/H5Table.cpp)
    cmake_build(
        cmake,
        source,
        build,
        prefix,
        [
            "-DBUILD_STATIC_LIBS=ON",
            "-DBUILD_TESTING=OFF",
            "-DHDF5_BUILD_TOOLS=OFF",
            "-DHDF5_BUILD_UTILS=OFF",
            "-DHDF5_BUILD_EXAMPLES=OFF",
            "-DHDF5_BUILD_HL_LIB=OFF",
            "-DHDF5_BUILD_CPP_LIB=OFF",
            "-DHDF5_BUILD_FORTRAN=OFF",
            "-DHDF5_BUILD_JAVA=OFF",
            "-DHDF5_ENABLE_PARALLEL=OFF",
            "-DHDF5_ENABLE_THREADSAFE=OFF",
            "-DHDF5_ENABLE_SZIP_SUPPORT=OFF",
            "-DHDF5_ENABLE_PLUGIN_SUPPORT=OFF",
            "-DHDF5_ENABLE_Z_LIB_SUPPORT=ON",
            "-DZLIB_USE_EXTERNAL=OFF",
            *zlib_cmake_options(prefix, zlib_prefix),
        ],
    )


def patch_chemfiles(build: Path) -> None:
    """Apply the compatibility fixes after CMake unpacks the vendored headers."""
    external = build / "external"
    fmt = external / "fmt/include/fmt/format.h"
    msgpack = external / "mmtf-cpp/msgpack-c/include/msgpack/v1/cpp_config_decl.hpp"
    patches = (
        # Recent MSVC can define _SECURE_SCL as zero without checked iterators.
        (
            fmt,
            b"#ifdef _SECURE_SCL\n// Make a checked iterator",
            b"#if defined(_SECURE_SCL) && _SECURE_SCL\n// Make a checked iterator",
        ),
        # Calculate the byte count without char_traits<fmt::char8_t>.
        (
            fmt,
            b"reinterpret_cast<const char8_t*>(s)) {}",
            b"reinterpret_cast<const char8_t*>(s), std::strlen(s)) {}",
        ),
        # MessagePack uses type traits directly.
        (
            msgpack,
            b"#include <tuple>\n\nnamespace msgpack",
            b"#include <tuple>\n#include <type_traits>\n\nnamespace msgpack",
        ),
    )
    for header, original, patched in patches:
        source = header.read_bytes()
        original_count = source.count(original)
        patched_count = source.count(patched)
        if original_count == 1 and patched_count == 0:
            header.write_bytes(source.replace(original, patched, 1))
        elif original_count != 0 or patched_count != 1:
            raise RuntimeError(f"Unexpected Chemfiles vendored header: {header}")


def build_chemfiles(
    cmake: str,
    source: Path,
    build: Path,
    prefix: Path,
    *,
    zlib_prefix: Path | None = None,
) -> None:
    options = [
        "-DCHFL_BUILD_TESTS=OFF",
        # Use the caller's zlib and the copies of lzma and bzip2 in Chemfiles.
        "-DCHFL_SYSTEM_ZLIB=ON",
        *zlib_cmake_options(prefix, zlib_prefix),
    ]
    if sys.platform == "darwin":
        # chemfiles asks zlib.h for the 64-bit functions (_LARGEFILE64_SOURCE),
        # declared with off64_t, which macOS does not have (off_t is 64-bit);
        # its own copy of zlib takes care of it, an external one does not
        options += [
            "-DCMAKE_C_FLAGS=-Doff64_t=off_t",
            "-DCMAKE_CXX_FLAGS=-Doff64_t=off_t",
        ]
    elif WINDOWS:
        # Vendored TNG defaults this macro to dllexport on Windows, even
        # when its objects are archived inside static Chemfiles.
        options += [
            "-DCMAKE_C_FLAGS=-DDECLSPECDLLEXPORT=",
            "-DCMAKE_CXX_FLAGS=-DDECLSPECDLLEXPORT=",
        ]
    cmake_build(cmake, source, build, prefix, options, after_configure=patch_chemfiles)
    # licenses of the libraries included in chemfiles (all of them are also
    # reproduced in external/README.md)
    licenses = prefix / "licenses" / "chemfiles" / "external"
    licenses.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source / "external" / "README.md", licenses / "README.md")
    for path in sorted(build.glob("external/**/*")):
        if path.is_file() and path.name.upper().startswith(("LICENSE", "COPYING")):
            target = licenses / path.relative_to(build / "external")
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(path, target)


BUILDERS = {"zlib": build_zlib, "hdf5": build_hdf5, "chemfiles": build_chemfiles}
LICENSE_FILES = {
    "zlib": ["LICENSE"],
    "hdf5": ["COPYING", "COPYING_LBNL_HDF5"],
    "chemfiles": ["LICENSE"],
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("prefix", type=Path, help="installation prefix")
    arguments = parser.parse_args()
    prefix = arguments.prefix.resolve()
    stamp = prefix / "plumed-dependencies.txt"
    recipe_stamp = prefix / "plumed-dependencies-recipe.sha256"
    recipe = hashlib.sha256(Path(__file__).read_bytes()).hexdigest() + "\n"
    description = "".join(
        f"{name} {version}\n" for name, (version, _, _) in LIBRARIES.items()
    )
    if (
        stamp.is_file()
        and stamp.read_text() == description
        and recipe_stamp.is_file()
        and recipe_stamp.read_text() == recipe
        and all(
            (prefix / "licenses" / name / filename).is_file()
            for name, filenames in LICENSE_FILES.items()
            for filename in filenames
        )
    ):
        print(f"the libraries are already in {prefix}", flush=True)
        return
    cmake = shutil.which("cmake")
    if cmake is None:
        run([sys.executable, "-m", "pip", "install", "cmake"], cwd=Path.cwd())
        scripts = Path(sysconfig.get_path("scripts"))
        cmake = shutil.which("cmake", path=str(scripts)) or shutil.which("cmake")
    if cmake is None:
        raise RuntimeError("cmake is needed to build the libraries")
    prefix.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(
        prefix="plumed-dependencies-", ignore_cleanup_errors=True
    ) as temporary:
        work = Path(temporary)
        for name, (version, url, sha256) in LIBRARIES.items():
            print(f"building {name} {version}", flush=True)
            source = extract(download(url, sha256, work), work / f"source-{name}")
            BUILDERS[name](cmake, source, work / f"build-{name}", prefix)
            for license_file in LICENSE_FILES[name]:
                target = prefix / "licenses" / name / license_file
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(source / license_file, target)
    stamp.write_text(description)
    recipe_stamp.write_text(recipe)


if __name__ == "__main__":
    main()
