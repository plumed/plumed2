"""Check the existing installed link-file generator without a Windows build."""

import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

PYTHON_ROOT = Path(__file__).resolve().parents[1]
SOURCE_ROOT = (
    PYTHON_ROOT / "plumed_source"
    if (PYTHON_ROOT / "plumed_source").is_dir()
    else PYTHON_ROOT.parent
)


@unittest.skipUnless(shutil.which("cmake"), "cmake is unavailable")
class TestCMakeLinkFiles(unittest.TestCase):
    def test_installed_paths_survive_source_removal(self):
        for name in ("prefix", "prefix with spaces"):
            with self.subTest(prefix=name), tempfile.TemporaryDirectory() as temporary:
                root = Path(temporary)
                prefix = root / name
                libdir = prefix / "lib"
                output = libdir / "plumed" / "src" / "lib"
                output.mkdir(parents=True)
                source = root / "removed source checkout"
                installed_source = libdir / "plumed" / "fortran" / "plumed.f90"
                installed_source.parent.mkdir()
                installed_source.write_text("! installed wrapper fixture\n")
                kernel = libdir / "plumedKernel.lib"
                kernel.touch()
                generator = SOURCE_ROOT / "cmake-msvc" / "PlumedInstall.cmake"
                script = root / "check.cmake"
                script.write_text(
                    f'include("{generator.as_posix()}")\n'
                    f'plumed_write_link_files("{kernel.as_posix()}" '
                    f'"{libdir.as_posix()}" plumed "{output.as_posix()}" '
                    f'"{source.as_posix()}")\n'
                    f'include("{output.as_posix()}/Plumed.cmake")\n'
                    f'if(NOT "${{PLUMED_FORTRAN}}" STREQUAL "{installed_source.as_posix()}")\n'
                    '  message(FATAL_ERROR "Fortran source must point into installation")\n'
                    "endif()\n"
                    'if(NOT EXISTS "${PLUMED_FORTRAN}")\n'
                    '  message(FATAL_ERROR "Installed Fortran source is unavailable")\n'
                    "endif()\n"
                    "foreach(variable PLUMED_STATIC_LOAD PLUMED_STATIC_DEPENDENCIES PLUMED_FORTRAN)\n"
                    "  list(LENGTH ${variable} count)\n"
                    "  if(NOT count EQUAL 1)\n"
                    '    message(FATAL_ERROR "Path split into multiple values: ${variable}")\n'
                    "  endif()\n"
                    "endforeach()\n"
                    f'if(NOT "${{PLUMED_STATIC_LOAD}}" STREQUAL "{kernel.as_posix()}")\n'
                    '  message(FATAL_ERROR "Kernel path was changed")\n'
                    "endif()\n"
                )
                result = subprocess.run(
                    ["cmake", "-P", str(script)],
                    check=False,
                    capture_output=True,
                    text=True,
                )
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertIn(
                    f"PLUMED_FORTRAN={installed_source.as_posix()}\n",
                    (output / "Plumed.inc").read_text(),
                )


if __name__ == "__main__":
    unittest.main()
