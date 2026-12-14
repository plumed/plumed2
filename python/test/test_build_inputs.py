"""Check that Python packaging stages portable sources from used checkouts."""

import importlib.util
import os
import sys
import tempfile
import types
import unittest
import unittest.mock
from pathlib import Path

PYTHON_ROOT = Path(__file__).resolve().parents[1]
SOURCE_ROOT = (
    PYTHON_ROOT / "plumed_source"
    if (PYTHON_ROOT / "plumed_source").is_dir()
    else PYTHON_ROOT.parent
)

# Source staging and cache hashing do not require setuptools to be installed.
setuptools_stub = types.ModuleType("setuptools")
build_meta_stub = types.ModuleType("setuptools.build_meta")
setuptools_stub.build_meta = build_meta_stub
with unittest.mock.patch.dict(
    "sys.modules",
    {"setuptools": setuptools_stub, "setuptools.build_meta": build_meta_stub},
):
    spec = importlib.util.spec_from_file_location(
        "plumed_test_build_backend", PYTHON_ROOT / "build_backend.py"
    )
    backend = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(backend)


class TestBuildInputs(unittest.TestCase):
    def make_source_tree(self, root):
        root.mkdir()
        for name in backend.BUILD_INPUT_FILES:
            (root / name).write_text("fixture\n")
        for name in backend.BUILD_INPUT_DIRS:
            (root / name).mkdir()
        for name in ("plumed.f90", "plumed_f08.f90"):
            (root / "fortran" / name).write_bytes(
                (SOURCE_ROOT / "fortran" / name).read_bytes()
            )
        # Include nested artifacts, as compilers may use a module directory.
        modules = root / "fortran" / "modules"
        modules.mkdir()
        for name in ("probe.mod", "probe.smod"):
            (modules / name).write_bytes(b"compiler-specific module\x00")
        return root

    def assert_portable_sources(self, staged):
        for name in ("plumed.f90", "plumed_f08.f90"):
            self.assertEqual(
                (staged / "fortran" / name).read_bytes(),
                (SOURCE_ROOT / "fortran" / name).read_bytes(),
            )
        self.assertEqual(list(staged.rglob("*.mod")), [])
        self.assertEqual(list(staged.rglob("*.smod")), [])

    def test_build_staging_excludes_compiler_modules(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = self.make_source_tree(Path(temporary) / "source")
            staged = Path(temporary) / "staged"
            backend._copy_build_inputs(root, staged)
            self.assert_portable_sources(staged)

    @unittest.skipIf(sys.platform == "win32", "sdist staging uses Unix symlinks")
    def test_sdist_staging_excludes_compiler_modules(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = self.make_source_tree(Path(temporary) / "source")
            python_root = root / "python"
            python_root.mkdir()
            staged = Path(temporary) / "sdist-source"
            with unittest.mock.patch.object(backend, "PYTHON_ROOT", python_root):
                backend._copy_sdist_source(staged)
            self.assert_portable_sources(staged)
            self.assertFalse((staged / "src" / "include" / "plumed").exists())

    def test_cache_ignores_module_outputs_but_tracks_sources(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = self.make_source_tree(Path(temporary) / "source")
            with unittest.mock.patch.dict(os.environ, {"PLUMED_DEPENDENCIES": ""}):
                original = backend._runtime_cache_key(root, ["core"])
                for path in (root / "fortran" / "modules").iterdir():
                    path.write_bytes(b"different compiler output")
                self.assertEqual(backend._runtime_cache_key(root, ["core"]), original)
                for path in (root / "fortran" / "modules").iterdir():
                    path.unlink()
                self.assertEqual(backend._runtime_cache_key(root, ["core"]), original)
                (root / "fortran" / "plumed_f08.f90").write_text("changed source")
                self.assertNotEqual(
                    backend._runtime_cache_key(root, ["core"]), original
                )


if __name__ == "__main__":
    unittest.main()
