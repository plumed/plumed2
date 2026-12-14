"""Check shared zlib, private HDF5 and Chemfiles, and numerical I/O in Conda."""

import ctypes
import gzip
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile


def check_io(kernel, h5py=None):
    library = ctypes.CDLL(str(kernel), mode=os.RTLD_GLOBAL)

    def run(arguments):
        create = library.plumed_plumedmain_create
        create.argtypes = []
        create.restype = ctypes.c_void_p
        cmd = library.plumed_plumedmain_cmd
        cmd.argtypes = [ctypes.c_void_p, ctypes.c_char_p, ctypes.c_void_p]
        cmd.restype = None
        finalize = library.plumed_plumedmain_finalize
        finalize.argtypes = [ctypes.c_void_p]
        finalize.restype = None
        state = create()
        assert state
        result = ctypes.c_int(-1)
        cmd(state, b"CLTool setArgvLine", ctypes.c_char_p(arguments))
        cmd(state, b"CLTool run", ctypes.byref(result))
        finalize(state)
        assert result.value == 0, (arguments, result.value)

    frame = "2\nprobe\nAr 0 0 0\nAr 0 0 10\n"
    with gzip.open("traj.xyz.gz", "wt") as stream:
        stream.write(frame)
    with gzip.open("input.gz", "wt") as stream:
        stream.write("#! FIELDS time q\n0.0 2.5\n")
    Path("plumed.dat").write_text(
        "d: DISTANCE ATOMS=1,2 NOPBC\n"
        "q: READ FILE=input.gz VALUES=q IGNORE_TIME\n"
        "PRINT ARG=d,q FILE=colvar.gz\n"
        "PRINT ARG=d,q FILE=table.hpa\n"
    )
    Path("restart.dat").write_text(
        "d: DISTANCE ATOMS=1,2 NOPBC\nPRINT ARG=d FILE=restart.hpa\n"
    )
    run(b"plumed driver --itraj traj.xyz.gz")
    run(b"plumed h5convert --input table.hpa --output table.txt")
    with gzip.open("colvar.gz", "rt") as stream:
        for content in (stream.read(), Path("table.txt").read_text()):
            rows = [
                line.split()[1:]
                for line in content.splitlines()
                if not line.startswith("#")
            ]
            assert [tuple(map(float, row)) for row in rows] == [(1.0, 2.5)], rows

    Path("restart.xyz").write_text(frame + "2\nold tail\nAr 0 0 0\nAr 0 0 20\n")
    run(b"plumed driver --itraj restart.xyz --plumed restart.dat")
    Path("restart.xyz").write_text("2\nnew tail\nAr 0 0 0\nAr 0 0 40\n")
    run(
        b"plumed driver --itraj restart.xyz --plumed restart.dat --restart --initial-step 1"
    )
    run(b"plumed h5convert --input restart.hpa --output restart.txt")
    rows = [
        tuple(map(float, line.split()))
        for line in Path("restart.txt").read_text().splitlines()
        if not line.startswith("#")
    ]
    assert rows == [(0.0, 1.0), (1.0, 4.0)], rows

    if h5py is not None:
        run(b"plumed h5convert --input table.hpa --output table.h5")
        with h5py.File("table.h5") as table:
            (block,) = table.values()
            assert list(block["d"]) == [1.0]
            assert list(block["q"]) == [2.5]
        with h5py.File("h5py.h5", "w") as table:
            table["value"] = [5.0]
        with h5py.File("h5py.h5") as table:
            assert list(table["value"]) == [5.0]


def check_package(prefix):
    macos = sys.platform == "darwin"
    suffix = "dylib" if macos else "so"
    kernel = prefix / f"lib/libplumedKernel.{suffix}"
    record = None
    for path in (prefix / "conda-meta").glob("plumed-*.json"):
        candidate = json.loads(path.read_text())
        if candidate["name"] == "plumed":
            record = candidate
            break
    assert record is not None, prefix
    runtime = {spec.split()[0] for spec in record["depends"]}
    assert "libzlib" in runtime, runtime
    forbidden = {"chemfiles-lib", "hdf5", "zlib"}
    for field in ("depends", "constrains"):
        leaks = {spec.split()[0] for spec in record.get(field, ())} & forbidden
        assert not leaks, (field, leaks)
    command = ["otool", "-L"] if macos else ["readelf", "-d"]
    kernel_imports = subprocess.check_output([*command, kernel], text=True)
    zlib_import = (
        r"(?m)^\s+@(?:rpath|loader_path)/libz\.1\.dylib\s+\("
        if macos
        else r"\(NEEDED\)[^\n]*\[libz\.so\.1\]"
    )
    assert re.search(zlib_import, kernel_imports), kernel_imports
    executable_imports = subprocess.check_output(
        [*command, prefix / "bin/plumed"], text=True
    )
    for imports in (kernel_imports, executable_imports):
        assert not re.search(r"lib(?:chemfiles|hdf5(?:_hl)?)\.", imports), imports
    for path in (
        prefix / "lib/plumed/src/config/compile_options.sh",
        *sorted((prefix / "lib/pkgconfig").glob("plumed*.pc")),
    ):
        assert f"/lib/libz.{suffix}" not in path.read_text(), path
    print("Conda linkage verified for shared zlib and static HDF5 and Chemfiles.")
    with tempfile.TemporaryDirectory() as work:
        os.chdir(work)
        check_io(kernel)


if __name__ == "__main__":
    if sys.argv[1] == "--with-h5py":
        kernel = Path(sys.argv[2]).resolve()
        shared_hdf5 = kernel.with_name(f"libhdf5{kernel.suffix}")
        ctypes.CDLL(str(shared_hdf5), mode=os.RTLD_GLOBAL)

        import h5py

        print("Shared HDF5 from h5py:", h5py.version.hdf5_version, flush=True)
        assert h5py.version.hdf5_version != sys.argv[3]
        with tempfile.TemporaryDirectory() as work:
            os.chdir(work)
            check_io(kernel, h5py=h5py)
    else:
        check_package(Path(sys.argv[1]).resolve())
