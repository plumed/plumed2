"""NumPy buffers passed to cmd must not acquire temporary backing storage."""

import os
import tempfile
import unittest

import plumed

try:
    import numpy as np
except ImportError:
    np = None


@unittest.skipIf(np is None, "requires numpy")
class TestNumpyContiguity(unittest.TestCase):
    def test_reject_noncontiguous_buffers(self):
        for dtype in (np.double, np.intc, np.int_):
            base = np.zeros((4, 3), dtype=dtype)
            for value in (np.asfortranarray(base), base.T, base[::2], base[:, ::2]):
                with (
                    self.subTest(dtype=dtype, strides=value.strides),
                    plumed.Plumed() as p,
                ):
                    self.assertFalse(value.flags.c_contiguous)
                    for command in ("getApiVersion", "setPositions"):
                        with self.subTest(command=command):
                            with self.assertRaisesRegex(ValueError, "C-contiguous"):
                                p.cmd(command, value)
                    np.testing.assert_array_equal(base, 0)
                    np.testing.assert_array_equal(value, 0)

    def test_contiguous_output(self):
        with plumed.Plumed() as p:
            value = np.zeros(1, dtype=np.intc)
            p.cmd("getApiVersion", value)
            self.assertGreater(value[0], 0)

    def test_contiguous_retained_buffers(self):
        with tempfile.TemporaryDirectory() as logs, plumed.Plumed() as p:
            p.cmd("setNatoms", 2)
            p.cmd("setLogFile", os.path.join(logs, "plumed.log"))
            p.cmd("init")
            p.cmd("readInputLine", "d: DISTANCE ATOMS=1,2")
            p.cmd("readInputLine", "RESTRAINT ARG=d AT=0 KAPPA=1")
            positions = np.array([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]])
            forces = np.zeros_like(positions)
            masses = np.ones(2)
            virial = np.zeros((3, 3))
            p.cmd("setStep", 0)
            p.cmd("setPositions", positions)
            p.cmd("setMasses", masses)
            p.cmd("setForces", forces)
            p.cmd("setVirial", virial)
            p.cmd("calc")
            bias = np.zeros(1)
            p.cmd("getBias", bias)
            np.testing.assert_allclose(bias, [2.0])
            np.testing.assert_allclose(forces, [[2.0, 0.0, 0.0], [-2.0, 0.0, 0.0]])


if __name__ == "__main__":
    unittest.main()
