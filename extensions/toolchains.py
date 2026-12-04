"""Use the same CUDA and HIP rules as the native configure script."""

import subprocess
from pathlib import Path

CUDA_FLAGS = Path(__file__).resolve().parents[1] / "src/maketools/cuda-flags"


def cuda_flags(*arguments):
    return subprocess.check_output(
        [str(CUDA_FLAGS), *arguments], text=True
    ).splitlines()
