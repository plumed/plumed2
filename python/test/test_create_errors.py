import os
import subprocess
import sys
import textwrap
from pathlib import Path

import plumed
import pytest


def run_with_invalid_autoload(script, *args):
    # Set the environment before Python starts so it is also visible to a
    # Windows kernel linked to a separate C runtime.
    # Use the same package as the parent even when pytest runs from the source tree.
    result = subprocess.run(
        [sys.executable, "-c", textwrap.dedent(script), *args],
        cwd=Path(plumed.__file__).resolve().parents[1],
        env={**os.environ, "PLUMED_AUTOLOAD": "invalid"},
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr


@pytest.mark.parametrize("explicit", [False, True])
def test_constructor_reports_autoload_error(explicit):
    args = []
    if explicit:
        kernel = os.environ.get("PLUMED_KERNEL") or plumed._bundled_kernel_path()
        if kernel is None:
            pytest.skip("explicit kernel path unavailable")
        args.append(kernel)
    run_with_invalid_autoload(
        """
        import sys
        import plumed
        import pytest

        with pytest.raises(RuntimeError, match="Invalid PLUMED_AUTOLOAD"):
            plumed.Plumed(*sys.argv[1:])
        """,
        *args,
    )


def test_invalid_handle_reports_saved_error():
    run_with_invalid_autoload(
        """
        import plumed
        import pytest

        p = plumed.Plumed.__new__(plumed.Plumed)
        with pytest.raises(RuntimeError, match="Invalid PLUMED_AUTOLOAD"):
            p.__init__()
        with pytest.raises(RuntimeError, match="Invalid PLUMED_AUTOLOAD"):
            p.check_valid()
        with pytest.raises(RuntimeError, match="Invalid PLUMED_AUTOLOAD"):
            p.cmd("getApiVersion")
        """
    )


def test_check_valid_after_finalize():
    p = plumed.Plumed()
    p.check_valid()
    p.finalize()
    with pytest.raises(RuntimeError, match="not available"):
        p.check_valid()


def test_missing_kernel_keeps_path_in_error(tmp_path):
    kernel = tmp_path / "missing-kernel"
    with pytest.raises(RuntimeError) as error:
        plumed.Plumed(kernel=kernel)
    assert str(error.value) == f"Error loading PLUMED kernel at path {kernel}"
