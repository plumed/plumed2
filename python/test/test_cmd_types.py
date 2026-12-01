# Values passed to and returned by cmd whose C types depend on the platform
# (e.g. long is 32 bit on Windows, 64 bit on Linux and macOS)
import array
import os
import tempfile
import unittest

import plumed

try:
    import numpy as np

    HAS_NUMPY = True
except ImportError:
    HAS_NUMPY = False


def setUpModule():
    global LOGDIR
    LOGDIR = tempfile.TemporaryDirectory(ignore_cleanup_errors=True)


def tearDownModule():
    LOGDIR.cleanup()


def distance_kernel():
    p = plumed.Plumed()
    p.cmd("setNatoms", 4)
    p.cmd("setLogFile", os.path.join(LOGDIR.name, "test.log"))
    p.cmd("init")
    p.cmd("readInputLine", "d: DISTANCE ATOMS1=1,2 ATOMS2=3,4")
    return p


class TestIntegerArrays(unittest.TestCase):
    @unittest.skipUnless(HAS_NUMPY, "requires numpy")
    def test_numpy_integers(self):
        # np.int_ is 64 bit also on Windows with numpy>=2, where long is 32 bit
        for dtype in (np.int_, np.int64):
            with self.subTest(dtype=np.dtype(dtype).name), distance_kernel() as p:
                rank = np.zeros(1, dtype=dtype)
                p.cmd("getDataRank d", rank)
                self.assertEqual(rank[0], 1)
                shape = np.zeros(1, dtype=dtype)
                p.cmd("getDataShape d", shape)
                self.assertEqual(shape[0], 2)
        with distance_kernel() as p, self.assertRaises(ValueError):
            p.cmd("getDataRank d", np.zeros(1, dtype=np.int16))

    def test_array_long(self):
        with distance_kernel() as p:
            rank = array.array("l", [0])
            p.cmd("getDataRank d", rank)
            self.assertEqual(rank[0], 1)
            shape = array.array("l", [0])
            p.cmd("getDataShape d", shape)
            self.assertEqual(shape[0], 2)


@unittest.skipUnless(HAS_NUMPY, "requires numpy")
class TestBufferSafety(unittest.TestCase):
    def test_noncontiguous_arrays(self):
        for dtype in (np.double, np.intc, np.int_):
            base = np.zeros((4, 3), dtype=dtype)
            for values in (np.asfortranarray(base), base.T, base[::2], base[:, ::2]):
                with (
                    self.subTest(dtype=dtype, strides=values.strides),
                    plumed.Plumed() as p,
                ):
                    with self.assertRaisesRegex(ValueError, "C-contiguous"):
                        p.cmd("getApiVersion", values)
                    # Retained pointers must be rejected before reaching the kernel too.
                    with self.assertRaisesRegex(ValueError, "C-contiguous"):
                        p.cmd("setPositions", values)

    def test_unaligned_arrays(self):
        for dtype in (np.double, np.intc, np.int_):
            values = np.ndarray((2,), dtype=dtype, buffer=bytearray(32), offset=1)
            self.assertFalse(values.flags.aligned)
            with (
                self.subTest(dtype=dtype),
                plumed.Plumed() as p,
                self.assertRaisesRegex(ValueError, "aligned"),
            ):
                p.cmd("getApiVersion", values)

    def test_empty_arrays(self):
        values = [array.array(code) for code in ("d", "i", "l")]
        for dtype in (np.double, np.intc, np.int_):
            values.extend(
                np.empty(shape, dtype=dtype) for shape in ((0,), (0, 3), (3, 0))
            )
        with plumed.Plumed() as p:
            for value in values:
                with (
                    self.subTest(type=type(value), shape=getattr(value, "shape", None)),
                    self.assertRaisesRegex(ValueError, "empty"),
                ):
                    p.cmd("getApiVersion", value)

    def test_readonly_arrays(self):
        with plumed.Plumed() as p:
            natoms = np.array([2], dtype=np.intc)
            natoms.flags.writeable = False
            p.cmd("setNatoms", natoms)
            output = np.zeros(1, dtype=np.intc)
            output.flags.writeable = False
            with self.assertRaises(TypeError):
                p.cmd("getApiVersion", output)
            self.assertEqual(output[0], 0)

    def test_readonly_input_with_legacy_api(self):
        for api in (8, 9):
            # Model the API-version query while keeping a real kernel for commands.
            class VersionedPlumed(plumed.Plumed):
                reported_api = api

                def cmd(self, key, val=None):
                    if key == "getApiVersion":
                        val[0] = self.reported_api
                        return
                    return super().cmd(key, val)

            with self.subTest(api=api), VersionedPlumed() as p:
                values = np.array([2], dtype=np.intc)
                values.flags.writeable = False
                p.cmd("setNatoms", values)
                self.assertFalse(values.flags.writeable)
                self.assertEqual(values[0], 2)

    def test_contiguous_output(self):
        with plumed.Plumed() as p:
            output = np.zeros((1, 1), dtype=np.intc)
            # getApiVersion expects one element; use the linear view for that command.
            p.cmd("getApiVersion", output.reshape(-1))
            self.assertGreater(output[0, 0], 0)

    def test_retained_output(self):
        with distance_kernel() as p:
            output = np.zeros(2, dtype=np.double)
            p.cmd("getDataRank d", np.zeros(1, dtype=np.int_))
            p.cmd("setMemoryForData d", output)
            positions = np.array(
                [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 0.0, 0.0], [3.0, 0.0, 0.0]]
            )
            forces = np.zeros_like(positions)
            virial = np.zeros((3, 3))
            p.cmd("setStep", 0)
            p.cmd("setPositions", positions)
            masses = np.ones(4)
            p.cmd("setMasses", masses)
            p.cmd("setForces", forces)
            p.cmd("setVirial", virial)
            p.cmd("calc")
            np.testing.assert_allclose(output, [2.0, 3.0])


class TestExceptions(unittest.TestCase):
    def test_null_nested_exception(self):
        with plumed.Plumed() as p:
            for mode in (0, 1):
                p.cmd("setNestedExceptions", mode)
                with self.assertRaisesRegex(
                    RuntimeError, "test_nested_empty"
                ) as raised:
                    p.cmd("throw", "test_nested_empty")
                self.assertIsNone(raised.exception.__cause__)

    def test_nested_exceptions(self):
        with plumed.Plumed() as p:
            with self.assertRaises(plumed.PlumedError) as raised:
                p.cmd("throw", "test_nested1")
            self.assertIsNotNone(raised.exception.__cause__.__cause__)

    def test_filesystem_error_paths(self):
        # the kernel passes the paths as native strings without a terminator
        # (wchar_t on Windows): they must be decoded with their length
        with plumed.Plumed() as p, self.assertRaises(OSError) as raised:
            p.cmd(
                "throw",
                "std::filesystem::filesystem_error std::generic_category 2 "
                "first_path.dat second_path_longer.dat",
            )
        self.assertEqual(raised.exception.errno, 2)
        self.assertEqual(raised.exception.filename, "first_path.dat")
        self.assertEqual(raised.exception.filename2, "second_path_longer.dat")

    def test_filesystem_error_without_paths(self):
        with plumed.Plumed() as p, self.assertRaises(OSError) as raised:
            p.cmd("throw", "std::filesystem::filesystem_error std::generic_category 2")
        self.assertIsNone(raised.exception.filename)
        self.assertIsNone(raised.exception.filename2)


if __name__ == "__main__":
    unittest.main()
