#!/usr/bin/env python3
"""Run with python regtest/scripts/test_ksv_calibrate.py from the source root."""

import copy
import importlib.util
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location(
    "ksv_calibrate", ROOT / "scripts/ksv_calibrate.py"
)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


class CalibrationTests(unittest.TestCase):
    def setUp(self):
        identity = {
            key: "fixture"
            for key in (
                "chemical_signature",
                "hardware_signature",
                "runtime_signature",
                "input_sha256",
                "protocol",
            )
        }

        def candidate(name, times):
            return dict(
                name=name,
                options={
                    "BACKEND": "CPU" if name == "base" else "CUDA",
                    "CERTIFICATE_SKIN": 0.2,
                    "CERTIFICATE_RADIUS": 2.5,
                },
                identity=identity.copy(),
                environment={"PLUMED_NUM_THREADS": 1},
                validation=dict(
                    status="PASS", max_abs_cv_error=0, max_abs_derivative_virial_error=0
                ),
                trials=[dict(pair=i, ms_per_step=t) for i, t in enumerate(times)],
            )

        self.document = dict(
            schema=1,
            identity=identity,
            baseline="base",
            candidates=[
                candidate("base", [2, 2.1, 1.9]),
                candidate("gpu", [1, 1.1, 0.9]),
            ],
        )

    def test_control_is_paired_and_cannot_win(self):
        doc = self.document
        original = MODULE.choose(doc)
        self.assertNotIn("engine_control", original)
        control = dict(
            identity=doc["identity"].copy(),
            trials=[
                dict(pair=i, ms_per_step=t) for i, t in [(1, 1), (2, 0.3), (0, 0.25)]
            ],
        )
        doc["engine_control"] = control
        result = MODULE.choose(doc)
        ratios = result.pop("engine_control")
        self.assertEqual(result, original)
        self.assertAlmostEqual(ratios["gpu"]["median_time_ratio"], 3.0)
        self.assertAlmostEqual(ratios["gpu"]["median_extra_ms_per_step"], 0.6)
        for field, value in (("pair", 10), ("ms_per_step", 0)):
            bad = copy.deepcopy(doc)
            bad["engine_control"]["trials"][0][field] = value
            with self.assertRaises(ValueError):
                MODULE.choose(bad)
        control["identity"]["hardware_signature"] = "other"
        with self.assertRaises(ValueError):
            MODULE.choose(doc)

    def test_render_requires_an_action_and_a_standalone_preset(self):
        opts = {"BACKEND": "CUDA"}
        for source in (
            "KSV: VORONOI_DISTANCE GROUP1=1",
            "VORONOI_POSITION LABEL=KSV",
            "PRINT ARG=VORONOI_DISTANCE,KSV",
        ):
            with self.assertRaises(ValueError):
                MODULE.render(source, opts)
        source = "a: VORONOI_DISTANCE KSV GROUP1=1 BACKEND=CPU\nPRINT ARG=a\n"
        self.assertEqual(MODULE.render(source, opts), source.replace("CPU", "CUDA"))

    def test_calibrate_all_roles_sharing_an_assignment(self):
        common = "CENTERS=1-4 ASSIGNED=5-12 KSV REFERENCE=2 POWER=2"
        activity = "activity: VORONOI_COORDINATION " + common + " BACKEND=CPU\n"
        outside = (
            "outside: VORONOI_ROLE " + common + " ANCHORS=13,14 "
            "COMPLEMENT=1,1 SWITCH={RATIONAL R_0=2} BACKEND=CPU\n"
        )
        inside = "inside: CUSTOM ARG=activity,outside FUNC=x-y PERIODIC=NO\n"
        for source in (outside, activity + outside + inside):
            with self.subTest(source=source):
                self.assertEqual(
                    MODULE.render(source, {"BACKEND": "CUDA"}),
                    source.replace("BACKEND=CPU", "BACKEND=CUDA"),
                )
        with self.assertRaises(ValueError):
            MODULE.render(
                activity + outside.replace("KSV", "KAPPA=3"), {"BACKEND": "CUDA"}
            )

    def test_consistent_gain(self):
        self.assertEqual(MODULE.choose(self.document)["selected"], "gpu")

    def test_noisy_gain_retains_baseline(self):
        for trial, value in zip(
            self.document["candidates"][1]["trials"], [1.99, 2.05, 1.9]
        ):
            trial["ms_per_step"] = value
        self.assertEqual(MODULE.choose(self.document)["selected"], "base")

    def test_reject_changed_physics_or_identity(self):
        for field in (
            "chemical_signature",
            "hardware_signature",
            "runtime_signature",
            "protocol",
        ):
            doc = copy.deepcopy(self.document)
            doc["candidates"][1]["identity"][field] = "changed"
            with self.assertRaises(ValueError):
                MODULE.choose(doc)
        self.document["candidates"][1]["options"]["KAPPA"] = 4
        with self.assertRaises(ValueError):
            MODULE.choose(self.document)

    def test_reject_invalid_numbers(self):
        for invalid in (0, -1, float("nan"), float("inf")):
            doc = copy.deepcopy(self.document)
            doc["candidates"][1]["trials"][0]["ms_per_step"] = invalid
            with self.assertRaises(ValueError):
                MODULE.choose(doc)

    def test_failed_accuracy_is_not_selected(self):
        self.document["candidates"][1]["validation"]["max_abs_cv_error"] = 1
        self.assertEqual(MODULE.choose(self.document)["selected"], "base")

    def test_matched_trials_required(self):
        self.document["candidates"][1]["trials"][0]["pair"] = 100
        with self.assertRaises(ValueError):
            MODULE.choose(self.document)

    def test_second_fastest_qualified_candidate_can_win(self):
        # The fastest median is noisy; a slower candidate wins every pair.
        noisy = self.document["candidates"][1]
        for trial, value in zip(noisy["trials"], [0.5, 0.5, 2.0]):
            trial["ms_per_step"] = value
        stable = copy.deepcopy(noisy)
        stable["name"] = "stable"
        for trial, value in zip(stable["trials"], [1.0, 1.1, 0.9]):
            trial["ms_per_step"] = value
        self.document["candidates"].append(stable)
        self.assertEqual(MODULE.choose(self.document)["selected"], "stable")

    def test_reject_boolean_measurement_and_length(self):
        for field in ("timing", "length"):
            doc = copy.deepcopy(self.document)
            if field == "timing":
                doc["candidates"][1]["trials"][0]["ms_per_step"] = True
            else:
                doc["candidates"][1]["options"]["CERTIFICATE_SKIN"] = True
            with self.assertRaises(ValueError):
                MODULE.choose(doc)

    def test_duplicate_names_rejected_even_if_unqualified(self):
        bad = copy.deepcopy(self.document["candidates"][1])
        bad["validation"]["status"] = "FAIL"
        self.document["candidates"].insert(1, bad)
        with self.assertRaises(ValueError):
            MODULE.choose(self.document)

    def test_pair_order_does_not_change_selection(self):
        before = MODULE.choose(self.document)
        self.document["candidates"][1]["trials"].reverse()
        self.assertEqual(MODULE.choose(self.document), before)

    def test_cli_hash_and_no_overwrite(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "input.dat"
            original = (
                "sa: VORONOI_COORDINATION KSV CENTERS=1 ASSIGNED=2 "
                "REFERENCE=1 KAPPA=3 BACKEND=CPU\n"
            )
            source.write_text(original)
            digest = hashlib.sha256(source.read_bytes()).hexdigest()
            doc = copy.deepcopy(self.document)
            doc["identity"]["input_sha256"] = digest
            for candidate in doc["candidates"]:
                candidate["identity"]["input_sha256"] = digest
            measurements = root / "measurements.json"
            measurements.write_text(json.dumps(doc))
            out = root / "chosen"
            command = [
                sys.executable,
                str(ROOT / "scripts/ksv_calibrate.py"),
                "--measurements",
                str(measurements),
                "--plumed",
                str(source),
                "--output",
                str(out),
            ]
            run = subprocess.run(command, capture_output=True, text=True)
            self.assertEqual(run.returncode, 0, run.stderr)
            saved = {p.name: p.read_bytes() for p in out.iterdir()}
            self.assertIn("KAPPA=3", (out / "plumed.dat").read_text())
            self.assertEqual(source.read_text(), original)
            repeat = subprocess.run(command, capture_output=True, text=True)
            self.assertNotEqual(repeat.returncode, 0)
            self.assertEqual(saved, {p.name: p.read_bytes() for p in out.iterdir()})
            source.write_text(original + "# edited\n")
            mismatch = subprocess.run(
                command[:-1] + [str(root / "invalid")], capture_output=True, text=True
            )
            self.assertNotEqual(mismatch.returncode, 0)
            self.assertFalse((root / "invalid").exists())

    def test_render_preserves_definition_and_comments(self):
        line = (
            "sa: VORONOI_COORDINATION KSV CENTERS=1 ASSIGNED=2 "
            "REFERENCE=1 KAPPA=3 BACKEND=CPU # keep\n"
        )
        out = MODULE.render(line, {"BACKEND": "CUDA", "CERTIFICATE_SKIN": 0.2})
        self.assertIn("KAPPA=3", out)
        self.assertIn("# keep", out)
        self.assertNotIn("BACKEND=CPU", out)
        self.assertIn("BACKEND=CUDA", out)
        with self.assertRaises(ValueError):
            MODULE.render("sa: VORONOI_COORDINATION ...", {"BACKEND": "CPU"})


if __name__ == "__main__":
    unittest.main()
