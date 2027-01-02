#!/usr/bin/env python3
"""Exercise module packaging declarations, generated policy and build backends."""

import argparse
import copy
import hashlib
import importlib
import json
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
import unittest
import unittest.mock
from pathlib import Path

import yaml

source = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(source / "extensions"))
config_module = importlib.import_module("conda_config")
build_environment = config_module.build_environment
merge_policies = config_module.merge_policies
regression_selection = config_module.regression_selection
run_build = config_module.run_build
skip_selector = config_module.skip_selector
supported = config_module.supported
write_variants = config_module.write_variants
policy_module = importlib.import_module("conda_policy")
read_policy = policy_module.read_policy
validate_backend = policy_module.validate_backend
FeatureProbes = importlib.import_module("features").FeatureProbes
generate_catalog = importlib.import_module("inventory").generate_catalog

arguments = argparse.ArgumentParser(add_help=False)
arguments.add_argument("--base", type=Path)
options, remaining = arguments.parse_known_args()


class ModuleOptions(unittest.TestCase):
    def setUp(self):
        self.scratch = tempfile.TemporaryDirectory(prefix="plumed-module-options-")
        self.root = Path(self.scratch.name).resolve()
        self.addCleanup(self.scratch.cleanup)

    def policy(self, text=""):
        (self.root / "module.yml").write_text(
            "type: default-off\nuse: []\n" + (text or "conda: {}\n")
        )
        return read_policy(self.root)

    def test_defaults_and_missing_file(self):
        policy = read_policy(self.root)
        self.assertFalse(policy["dummy_package"])
        self.assertEqual(policy["test_hardware"], "none")
        self.assertFalse(policy["test_force_requirements"])
        self.assertEqual(policy["required_features"], [])

    def test_kernel_identity_changes_with_module_selection(self):
        tree = self.root / "identity"
        config = tree / "src/config"
        config.mkdir(parents=True)
        tools = tree / "src/maketools"
        tools.mkdir()
        for name in (
            "module-build-info",
            "find_modules.sh",
            "module-selection",
            "module-header",
            "module-header.awk",
        ):
            shutil.copy2(source / "src/maketools" / name, tools / name)
        (tree / "VERSION.txt").write_text("2.11\n")
        (tree / "Makefile.conf").write_text(
            "CXX=c++\nPLUMED_MODULE_ENABLED=\nPLUMED_MODULE_DISABLED=\n"
        )
        for module, kind in (("core", "always"), ("alpha", "default-off")):
            directory = tree / "src" / module
            directory.mkdir()
            (directory / "module.yml").write_text(f"type: {kind}\nuse: []\n")
            (directory / "Source.cpp").write_text("int value;\n")

        def identity():
            subprocess.run(
                ["bash", str(tools / "module-build-info")], cwd=config, check=True
            )
            return (config / "module-build-id").read_text()

        baseline = identity()
        configuration = tree / "Makefile.conf"
        original_config = configuration.read_text()
        configuration.write_text(
            original_config.replace(
                "PLUMED_MODULE_ENABLED=", "PLUMED_MODULE_ENABLED=alpha"
            )
        )
        self.assertNotEqual(identity(), baseline)
        configuration.write_text(original_config)
        self.assertEqual(identity(), baseline)
        declaration = tree / "src/core/module.yml"
        original = declaration.read_text()
        declaration.write_text(
            original
            + "description: Updated prose\nconda: {requirements: {host: [example]}}\n"
        )
        self.assertEqual(identity(), baseline)
        declaration.write_text(original.replace("use: []", "use: [alpha]"))
        self.assertNotEqual(identity(), baseline)
        declaration.write_text(original.replace("type: always", "type: default-on"))
        self.assertNotEqual(identity(), baseline)

    def test_inventory_reads_each_declaration_once(self):
        counts = {}
        original = Path.read_text

        def read(path, *args, **kwargs):
            if path.name == "module.yml":
                counts[path] = counts.get(path, 0) + 1
            return original(path, *args, **kwargs)

        with unittest.mock.patch.object(Path, "read_text", read):
            catalog = generate_catalog(write=False)
        self.assertEqual(len(counts), len(catalog["modules"]))
        self.assertTrue(all(count == 1 for count in counts.values()))

    def test_complete_unavailable_action_catalogue(self):
        output = self.root / "ModuleMap.inc"
        subprocess.run(
            ["bash", str(source / "src/maketools/makeModuleMap"), str(output)],
            cwd=source / "src/core",
            check=True,
            capture_output=True,
        )
        text = output.read_text()
        for action, module in (
            ("EMMIVOX", "isdb-pytorch"),
            ("DRR", "drr"),
            ("CUDACOORDINATION", "gpu_cuda_hip"),
            ("cuda-devices", "gpu_cuda_hip"),
            ("PYCVINTERFACE", "pycv"),
            ("PYFUNCTION", "pycv"),
            ("DISTANCE_VECTORACC", "gpu_openacc"),
        ):
            self.assertIn('"' + action + '", "' + module + '"', text)

    def test_requirements_specs_and_selectors(self):
        policy = self.policy(
            "conda:\n  requirements:\n    host:\n    - hdf5 * nompi_*\n    - spec: libpython\n      selector: py>=315\n    build:\n    - cmake\n    - ninja\n"
        )
        self.assertEqual(
            policy["host"],
            [{"spec": "hdf5 * nompi_*"}, {"spec": "libpython", "selector": "py>=315"}],
        )
        self.assertEqual(policy["build"], [{"spec": "cmake"}, {"spec": "ninja"}])

    def test_malformed_and_unknown_settings(self):
        for text in (
            "conda:\n  host_requirments:\n  - hdf5\n",
            "conda: []",
            'conda:\n  dummy_package: "true"\n',
            "conda:\n  dummy_package: maybe\n",
            "conda:\n  tests:\n    hardware: maybe\n",
            "conda:\n  cxxflags:\n  - spec: -O2\n    selector: linux\n",
            "conda:\n  platforms:\n  - linux\n",
            "conda:\n  required_features:\n  - boost\n",
        ):
            with self.subTest(text=text), self.assertRaises(ValueError):
                self.policy(text)

    def test_variant_pairs_and_invalid_combinations(self):
        valid = {
            "variants": {
                "nvhpc_version": ["25.11", "26.1"],
                "openacc_cuda_version": ["13.0", "13.1"],
            },
            "zip_keys": ["nvhpc_version,openacc_cuda_version"],
        }
        policy = self.policy(yaml.safe_dump({"conda": valid}))
        self.assertEqual(policy["variants"]["nvhpc_version"][0]["spec"], "25.11")
        invalid = []
        for key, value in (
            ("openacc_cuda_version", ["13.0"]),
            ("python", []),
            (
                "openacc_cuda_version",
                [
                    {"spec": "13.0", "selector": "linux"},
                    {"spec": "13.1", "selector": "linux"},
                ],
            ),
            ("python", [3.13]),
        ):
            changed = copy.deepcopy(valid)
            changed["variants"][key] = value
            invalid.append(changed)
        invalid.append(dict(valid, zip_keys=["missing,openacc_cuda_version"]))
        for changed in invalid:
            with self.subTest(policy=changed), self.assertRaises(ValueError):
                self.policy(yaml.safe_dump({"conda": changed}))

    def test_variant_template_override(self):
        policy = self.policy(
            "conda:\n  variants:\n    c_stdlib_version:\n    - '2.28'\n    python:\n    - '3.13'\n"
        )
        output = self.root / "conda_build_config.yaml"
        output.with_suffix(".yaml.in").write_text(
            'c_stdlib_version:\n  - "2.17"\nother:\n  - kept\n'
        )
        write_variants(output, [policy])
        text = output.read_text()
        self.assertEqual(text.count("c_stdlib_version:"), 1)
        self.assertNotIn("2.17", text)
        self.assertIn("kept", text)

    def test_shared_matrix_conflict(self):
        first = self.policy("conda:\n  variants:\n    python:\n    - '3.12'\n")
        second = copy.deepcopy(first)
        second["variants"]["python"] = [{"spec": "3.13"}]
        with self.assertRaises(ValueError):
            merge_policies([first, second])

    def test_libtorch_modules_share_one_version(self):
        # Native extensions are compiled in one environment, but each output
        # solves its own host environment and pins its run requirements to it.
        # An unversioned libtorch lets pytorch/isdb-pytorch follow a release that
        # libmetatomic-torch does not support yet, so they cannot be co-installed.
        specs = {
            name: entry["spec"]
            for name, module in generate_catalog(write=False)["modules"].items()
            for entry in module["conda"]["host"]
            if entry["spec"].split()[0] == "libtorch"
        }
        self.assertGreaterEqual(set(specs), {"pytorch", "isdb-pytorch", "metatomic"})
        self.assertEqual(len(set(specs.values())), 1, specs)
        self.assertNotEqual(next(iter(specs.values())).split()[1], "*", specs)

    def test_supported_platforms(self):
        policy = self.policy("conda:\n  platforms:\n  - linux-64\n  - linux-aarch64\n")
        self.assertTrue(supported(policy, "linux-64"))
        self.assertFalse(supported(policy, "osx-arm64"))
        self.assertIn("target_platform == 'linux-64'", skip_selector([policy]))

    def test_backend_restrictions(self):
        policy = self.policy("conda:\n  make_args:\n  - SOME_OPTION=ON\n")
        validate_backend(policy, "kernel", self.root)
        with self.assertRaises(ValueError):
            validate_backend(policy, "native", self.root)

    def test_environment_arguments_without_shell_evaluation(self):
        policy = self.policy(
            "conda:\n  cppflags:\n  - -I${PREFIX}/include path\n  cxxflags:\n  - -DTEST=1\n"
        )
        env = build_environment(policy, {"PREFIX": str(self.root), "CXXFLAGS": "-O2"})
        self.assertEqual(env["CXXFLAGS"], "-O2 -DTEST=1")
        self.assertIn("include path", env["CPPFLAGS"])
        self.assertEqual(env["PLUMED_CONDA_BUILD"], "1")
        with self.assertRaises(KeyError):
            build_environment(policy, {})

    def test_real_configure_backend_arguments(self):
        policy = self.policy(
            "conda:\n  configure_flags:\n  - --example=${PREFIX}/with space\n  cxxflags:\n  - -DTEST=1\n"
        )
        script = self.root / "configure"
        record = self.root / "record.json"
        script.write_text(
            '#!/usr/bin/env python3\nimport json,os,sys\nfrom pathlib import Path\nPath(os.environ["RECORD"]).write_text(json.dumps([sys.argv[1:],os.environ["CXXFLAGS"]]))\n'
        )
        script.chmod(0o755)
        catalog = {
            "modules": {"tools": {"type": "always", "source_use": [], "conda": policy}},
        }
        self.assertEqual(
            run_build(
                catalog,
                "kernel",
                [str(script)],
                dict(
                    os.environ,
                    PREFIX=str(self.root),
                    RECORD=str(record),
                    CXXFLAGS="-O2",
                ),
            ),
            0,
        )
        self.assertEqual(
            json.loads(record.read_text()),
            [
                [
                    "--example=" + str(self.root / "with space"),
                    "--enable-modules=none:tools",
                ],
                "-O2 -DTEST=1",
            ],
        )

    def test_required_optional_disabled_probes(self):
        probe = object.__new__(FeatureProbes)
        called = []

        def unavailable(feature):
            called.append(feature)
            return False, [], []

        probe.probe = unavailable
        flags, libraries, features = probe.module_flags(["FFTW"])
        self.assertFalse(features["FFTW"])
        self.assertEqual(libraries, [])
        with self.assertRaisesRegex(ValueError, "Required conda feature FFTW"):
            probe.module_flags(["FFTW"], required=["FFTW"])
        with self.assertRaisesRegex(ValueError, "No native compile/link probe"):
            probe.module_flags([], required=["UNKNOWN"])
        called.clear()
        flags, _, features = probe.module_flags(["FFTW"], disabled=["FFTW"])
        self.assertEqual(called, [])
        self.assertEqual(flags, ["-U__PLUMED_HAS_FFTW"])
        self.assertFalse(features["FFTW"])

    def test_feature_link_flags_keep_archive_dependency_order(self):
        probe = object.__new__(FeatureProbes)
        provider = ["-lhdf5_hl", "-lhdf5"]
        archive = ["-litensor", "-lopenblas"]
        flags = {"LIBHDF5": provider, "LIBITENSOR": archive + provider}
        probe.probe = lambda feature: (True, [], flags[feature])
        _, libraries, _ = probe.module_flags([], required=flags)
        self.assertEqual(libraries, provider + archive + provider)

    def test_feature_policy_conflict(self):
        with self.assertRaises(ValueError):
            self.policy(
                "conda:\n  required_features:\n  - FFTW\n  disabled_features:\n  - FFTW\n"
            )
        with self.assertRaises(ValueError):
            merge_policies(
                [
                    self.policy("conda:\n  required_features:\n  - FFTW\n"),
                    self.policy("conda:\n  disabled_features:\n  - FFTW\n"),
                ],
                shared_features=True,
            )

    def test_existing_declarations_and_regression_selection(self):
        catalog = generate_catalog(write=False)
        self.assertEqual(
            [
                v["spec"]
                for v in catalog["modules"]["gpu_cuda_hip"]["conda"]["variants"][
                    "cuda_compiler_version"
                ]
            ],
            ["12.9", "13.0"],
        )
        self.assertEqual(
            len(catalog["modules"]["pycv"]["conda"]["variants"]["python"]), 5
        )
        tests = regression_selection(catalog)["tests"]
        self.assertEqual(len(tests), 10)
        hdf5_tests = [case for case in tests if case["module"] == "hdf5"]
        self.assertEqual(len(hdf5_tests), 4)
        self.assertTrue(
            all(case["packages"] == ["plumed-ext-hdf5"] for case in hdf5_tests)
        )
        fourier = next(case for case in tests if case["module"] == "fourier")
        self.assertNotIn("plumed-ext-symfunc", fourier["packages"])
        self.assertTrue(all(not case["force_requirements"] for case in tests))
        self.assertTrue(
            all(
                not item["conda"]["required_features"]
                for item in catalog["modules"].values()
            )
        )
        for path in source.glob("src/*/module.yml"):
            if "conda:" in path.read_text():
                self.assertIn("conda/module-options.md", path.read_text(), path)

    def test_extension_configure_dependency_toolchain(self):
        tree = self.root / "source"
        files = (
            "configure",
            "extensions/conda_policy.py",
            "extensions/configure.py",
            "extensions/inventory.py",
            "extensions/metadata.py",
            "extensions/python_embed.py",
            "extensions/toolchains.py",
            "src/maketools/cuda-flags",
            "src/maketools/module_header.py",
            "src/maketools/resolve-modules.awk",
        )
        for name in files:
            target = tree / name
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(source / name, target)
        for name, metadata in (
            ("requested", "use: [device, builtin]\n"),
            ("device", "use: []\ntoolchain: cuda\n"),
            ("builtin", "use: [openacc]\n"),
            ("openacc", "use: []\ntoolchain: openacc\nplacement: extension\n"),
        ):
            target = tree / "src" / name / "module.yml"
            target.parent.mkdir()
            target.write_text("type: default-off\n" + metadata)
        base = self.root / "base"
        program = base / "bin/plumed"
        program.parent.mkdir(parents=True)
        (base / "lib").mkdir()
        (base / "lib/libplumedKernel.so").touch()
        headers = base / "include/plumed/wrapper"
        headers.mkdir(parents=True)
        (headers / "Plumed.h").touch()
        program.write_text(
            '#!/bin/sh\n[ "$1" != --no-mpi ] || shift\ncase "$1" in\n'
            "config) echo SOEXT=so ;;\n"
            "info) printf '%s\\n' /unused/lib/plumed /unused/include ;;\n"
            "--list-modules) echo builtin ;;\n"
            "--module-build-id) echo fixture-id ;;\nesac\n"
        )
        program.chmod(0o755)
        env = dict(os.environ, PLUMED_CONDA_BUILD="0")
        env.pop("ACCTARGET", None)
        python_path = str(Path(sys.executable).parent)
        env["PATH"] = os.pathsep.join((python_path, env["PATH"]))
        command = [
            "bash",
            "configure",
            f"--with-extension-base={base}",
            "--enable-extension-modules=requested",
            f"HIPCC={program}",
            f"NVCC={base / 'missing-nvcc'}",
        ]
        result = subprocess.run(
            [*command, "--enable-hip"],
            cwd=tree,
            env=env,
            text=True,
            capture_output=True,
            timeout=30,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        config = tree / "Makefile.conf"
        original = config.read_text()
        self.assertIn("EXTENSION_CUDA_BACKEND=hipcc\n", original)
        self.assertIn("EXTENSION_MODULES=requested\n", original)
        self.assertNotIn("EXTENSION_NVCXX=", original)
        self.assertIn("EXTENSION_CUDART=shared\n", original)
        self.assertIn(f"EXTENSION_PREFIX={base}\n", original)
        self.assertIn(f"EXTENSION_BASE_LIBDIR={base / 'lib'}\n", original)
        self.assertIn(f"EXTENSION_BASE_HEADERS={base / 'include/plumed'}\n", original)
        result = subprocess.run(
            command, cwd=tree, env=env, text=True, capture_output=True, timeout=30
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("missing-nvcc not found", result.stderr)
        self.assertEqual(config.read_text(), original)
        prefix = self.root / "install"
        result = subprocess.run(
            [
                *command,
                "--enable-extension-modules=requested:openacc",
                "--with-cudart=static",
                f"--prefix={prefix}",
                "--enable-hip",
                f"NVCXX={program}",
                "NVCCFLAGS=-O2 -g",
            ],
            cwd=tree,
            env=env,
            text=True,
            capture_output=True,
            timeout=30,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        updated = config.read_text()
        for field in (
            f"EXTENSION_PREFIX={prefix}",
            "EXTENSION_MODULES=requested openacc",
            "EXTENSION_CUDART=static",
            "EXTENSION_ACCTARGET=gpu",
            "EXTENSION_NVCCFLAGS=-O2 -g",
        ):
            self.assertIn(field + "\n", updated)
        for option in ("--enable-hip=maybe", "--with-cudart=maybe", "CXX=clang++"):
            result = subprocess.run(
                [*command, option],
                cwd=tree,
                env=env,
                text=True,
                capture_output=True,
                timeout=30,
            )
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(option.partition("=")[0], result.stderr)
            self.assertEqual(config.read_text(), updated)

    @unittest.skipUnless(options.base, "installed kernel supplied by conda integration")
    def test_real_native_extension_policy(self):
        base = options.base.resolve()
        tree = self.root / "source"
        (tree / "extensions").mkdir(parents=True)
        for file in (source / "extensions").glob("*.py"):
            shutil.copy2(file, tree / "extensions" / file.name)
        shutil.copy2(source / "COPYING.LESSER", tree / "COPYING.LESSER")
        (tree / "src/maketools").mkdir(parents=True)
        for name in ("module_header.py", "resolve-modules.awk", "publish-install"):
            shutil.copy2(source / "src/maketools" / name, tree / "src/maketools" / name)
        for module, kind in (
            ("tools", "always"),
            ("policy-fixture", "default-off"),
            ("policy-dependency", "default-off"),
        ):
            directory = tree / "src" / module
            directory.mkdir(parents=True)
            (directory / "module.yml").write_text(f"type: {kind}\nuse: []\n")
            if module == "policy-fixture":
                (directory / "module.yml").write_text(
                    f"type: {kind}\nuse: [tools, policy-dependency]\n"
                )
        # USE must remain a native dependency even if ordinary code imports no
        # symbols from B (e.g. a header-only use); linkers may discard unused DSOs.
        (tree / "src/policy-dependency/Unused.cpp").write_text(
            '#include "Value.hpp"\n#ifdef PLUMED_POLICY_TEST\n#error module-specific flag leaked\n#endif\nextern "C" int dependency_test(){return POLICY_VALUE;}\n'
        )
        value_header = tree / "src/policy-dependency/Value.hpp"
        value_header.write_text("#define POLICY_VALUE 7\n")
        for component in ("blas", "lapack"):
            destination = tree / "src" / component
            destination.mkdir()
            shutil.copy2(source / "src" / component / (component + ".h"), destination)
        module = tree / "src/policy-fixture"
        (module / "Check.cpp").write_text(
            '#include "policy-dependency/Value.hpp"\n#ifndef PLUMED_POLICY_TEST\n#error conda flag missing\n#endif\n#ifdef __PLUMED_HAS_FFTW\n#error disabled feature still visible\n#endif\nextern "C" int policy_test(){return POLICY_VALUE+PLUMED_POLICY_TEST;}\n'
        )
        with (module / "module.yml").open("a") as declaration:
            declaration.write(
                yaml.safe_dump(
                    {
                        "conda": {
                            "cxxflags": ["-DPLUMED_POLICY_TEST=1"],
                            "disabled_features": ["FFTW"],
                            "ldflags": [
                                "-Wl,-dead_strip_dylibs"
                                if sys.platform == "darwin"
                                else "-Wl,--as-needed"
                            ],
                        }
                    }
                )
            )
        prefix = self.root / "installed"
        program = base / "bin/plumed"
        # The installed runtime deliberately has no compiler package. This tiny
        # C export/identity fixture uses the test host compiler, retaining the
        # installed ABI CPPFLAGS and testing the module-owned additions.
        compiler_marker = self.root / "host-compiler-used"
        compiler_wrapper = self.root / "host-cxx"
        host_compiler = shlex.split(os.environ.get("CXX", "c++"))
        compiler_wrapper.write_text(
            f"#!{sys.executable}\n"
            "import pathlib,subprocess,sys\n"
            f"pathlib.Path({str(compiler_marker)!r}).touch()\n"
            f"raise SystemExit(subprocess.call({host_compiler!r} + sys.argv[1:]))\n"
        )
        compiler_wrapper.chmod(0o755)
        env = dict(
            os.environ,
            PLUMED_AUTOLOAD="0",
            CXX=str(compiler_wrapper),
            CXXFLAGS="-O2 -std=c++17 -fPIC",
        )
        configuration = subprocess.check_output(
            [str(program), "config", "makefile_conf"], env=env, text=True
        )
        identity = subprocess.check_output(
            [str(program), "--module-build-id"], env=env, text=True
        ).strip()
        soext = next(
            line.split("=", 1)[1]
            for line in configuration.splitlines()
            if line.startswith("SOEXT=")
        )
        kernel = base / "lib" / ("libplumedKernel." + soext)
        kernel_digest = hashlib.sha256(kernel.read_bytes()).digest()
        shutil.copy2(source / "configure", tree / "configure")
        shutil.copy2(source / "Makefile", tree / "Makefile")
        shutil.copy2(source / "extensions/Makefile", tree / "extensions/Makefile")
        shutil.copy2(source / "extensions/install.mk", tree / "extensions/install.mk")
        env["PATH"] = os.pathsep.join((str(Path(sys.executable).parent), env["PATH"]))
        configure = [
            "bash",
            "configure",
            f"--with-extension-base={base}",
            "--enable-extension-modules=policy-fixture",
            f"--prefix={prefix}",
        ]
        configured = subprocess.run(
            configure,
            cwd=tree,
            env=env,
            text=True,
            capture_output=True,
            check=False,
            timeout=60,
        )
        self.assertEqual(
            configured.returncode, 0, configured.stdout + configured.stderr
        )
        persisted = (tree / "Makefile.conf").read_bytes()
        self.assertTrue(persisted.startswith(configuration.encode()))
        self.assertIn(b"EXTENSION_MODULES=policy-fixture\n", persisted)
        self.assertIn(f"EXTENSION_BUILD_ID={identity}".encode(), persisted)
        for name in ("nonexistent-test-module", "tools"):
            invalid = subprocess.run(
                [
                    "bash",
                    "configure",
                    f"--with-extension-base={base}",
                    f"--enable-extension-modules={name}",
                    f"--prefix={prefix}",
                ],
                cwd=tree,
                env=env,
                text=True,
                capture_output=True,
                check=False,
                timeout=60,
            )
            self.assertNotEqual(invalid.returncode, 0, invalid.stdout + invalid.stderr)
            self.assertEqual((tree / "Makefile.conf").read_bytes(), persisted)
        command = [sys.executable, "extensions/build.py", "install"]
        negative = subprocess.run(
            command,
            check=False,
            cwd=tree,
            env=dict(env, PLUMED_CONDA_BUILD="0"),
            text=True,
            capture_output=True,
            timeout=120,
        )
        self.assertNotEqual(negative.returncode, 0)
        compiler_marker.unlink(missing_ok=True)
        # Makefile.conf assignments override environment variables. Use Make's
        # command-line precedence to select the test host compiler explicitly.
        positive = subprocess.run(
            ["make", "install", f"CXX={env['CXX']}", f"CXXFLAGS={env['CXXFLAGS']}"],
            check=False,
            cwd=tree,
            env=dict(env, PLUMED_CONDA_BUILD="1"),
            text=True,
            capture_output=True,
            timeout=120,
        )
        self.assertEqual(positive.returncode, 0, positive.stdout + positive.stderr)
        self.assertTrue(
            compiler_marker.exists(), "Make ignored the host compiler override"
        )
        self.assertEqual(
            json.loads((tree / "_extensions/modules.json").read_text()),
            ["policy-dependency", "policy-fixture"],
        )
        self.assertEqual(hashlib.sha256(kernel.read_bytes()).digest(), kernel_digest)
        self.assertFalse((prefix / "lib" / kernel.name).exists())
        report = json.loads(
            (prefix / "lib/plumed/plugins/policy-fixture.json").read_text()
        )
        self.assertFalse(report["optional_features"]["FFTW"])
        presence = subprocess.run(
            [
                str(program),
                "--load-module=policy-fixture",
                "modules",
                "--has",
                "policy-fixture",
                "policy-dependency",
                "-q",
            ],
            env=dict(env, PLUMED_MODULE_PATH=str(prefix / "lib/plumed/plugins")),
            capture_output=True,
            check=False,
            timeout=30,
        )
        self.assertEqual(presence.returncode, 0, presence.stderr)
        query = subprocess.run(
            [
                str(program),
                "--load-module=policy-fixture",
                "modules",
                "--module",
                "policy-fixture",
                "--has-feature",
                "fftw",
                "-q",
            ],
            check=False,
            env=dict(env, PLUMED_MODULE_PATH=str(prefix / "lib/plumed/plugins")),
            capture_output=True,
            timeout=30,
        )
        self.assertEqual(query.returncode, 1, query.stderr)
        library = next((prefix / "lib").glob("libplumed-ext-policy-fixture.*"))

        def value():
            return subprocess.check_output(
                [
                    sys.executable,
                    "-c",
                    "import ctypes,sys; print(ctypes.CDLL(sys.argv[1]).policy_test())",
                    str(library),
                ],
                text=True,
                env=env,
            ).strip()

        self.assertEqual(value(), "8")
        value_header.write_text("#define POLICY_VALUE 41\n")
        for target in ("build", "install"):
            rebuilt = subprocess.run(
                [sys.executable, "extensions/build.py", target],
                cwd=tree,
                env=dict(env, PLUMED_CONDA_BUILD="1"),
                capture_output=True,
                text=True,
                check=False,
                timeout=120,
            )
            self.assertEqual(rebuilt.returncode, 0, rebuilt.stdout + rebuilt.stderr)
        self.assertEqual(
            value(),
            "42",
            "Rebuild used a cached object or stale installed dependency header",
        )


if __name__ == "__main__":
    unittest.main(argv=[sys.argv[0], *remaining])
