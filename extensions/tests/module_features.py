#!/usr/bin/env python3
"""Check kernel/extension build-feature vectors without cross-module leakage."""

import argparse
import importlib
import json
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from lifetime import check_lifetime

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--base", type=Path, required=True)
parser.add_argument(
    "--bash", action="append", help="Bash executable to test (repeatable)"
)
args = parser.parse_args()
base = args.base.resolve()
check_lifetime(base)
program = str(base / "bin/plumed")
source = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(source / "extensions"))
module_symbol = importlib.import_module("symbols").module_symbol

env = dict(os.environ, PLUMED_AUTOLOAD="0")
soext = subprocess.check_output(
    [program, "info", "--soext"], text=True, env=env
).strip()
compiler = shlex.split(os.environ.get("CXX", "c++"))

# Run on-demand loader errors through the instrumented kernel. OpenACC is
# extension-only, so the kernel's own registrations cannot mask this fixture.
with tempfile.TemporaryDirectory(prefix="plumed-module-failures-") as directory:
    root = Path(directory)
    library = root / ("fake." + soext)
    library.touch()
    registration = root / "gpu_openacc.plumed"
    registration.write_text(
        f"module gpu_openacc\nbuild wrong\nlibrary {library.name}\n"
    )
    automatic = dict(env, PLUMED_AUTOLOAD="AUTO", PLUMED_MODULE_PATH=str(root))
    automatic.pop("PLUMED_MODULE_OVERRIDE", None)
    command = [program, "--no-mpi", "manual", "--action", "DISTANCE_VECTORACC"]
    wrong = subprocess.run(
        command,
        env=dict(automatic, PLUMED_MODULE_OVERRIDE=f"gpu_openacc={library}"),
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    assert (
        wrong.returncode == 1
        and "was built for a different PLUMED base" in wrong.stderr
    ), wrong.stderr
    (root / "second.plumed").write_text(
        "module gpu_openacc\nbuild wrong\nlibrary second.so\n"
    )
    ambiguous = subprocess.run(
        command,
        env=automatic,
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    assert (
        ambiguous.returncode == 1 and "Ambiguous module gpu_openacc" in ambiguous.stderr
    ), ambiguous.stderr

with tempfile.TemporaryDirectory(prefix="plumed-module-features-") as scratch:
    root = Path(scratch)
    env["PLUMED_MODULE_PATH"] = str(root)
    for name, feature, dependencies in (
        ("feature-a", "TEST_ALPHA", []),
        ("feature_a", "TEST_UNDERSCORE", []),
        ("feature_b", "TEST_BETA", ["feature-a"]),
    ):
        subprocess.run(
            [
                os.sys.executable,
                str(source / "extensions/register.py"),
                "--plumed",
                program,
                "--module",
                name,
                "--library",
                str(root / (name + "." + soext)),
                "--features",
                feature,
                "--requires",
                *dependencies,
                "--output",
                str(root / name),
            ],
            check=True,
            env=env,
            timeout=30,
        )
        identity = root / name / "module_identity.cpp"
        if dependencies:
            with identity.open("a") as handle:
                handle.write(
                    f'extern "C" const char* {module_symbol(dependencies[0])}();\n'
                    f'extern "C" const void* feature_dependency() {{ return reinterpret_cast<const void*>(&{module_symbol(dependencies[0])}); }}\n'
                )
        flags = ["-dynamiclib"] if soext == "dylib" else ["-shared", "-fPIC"]
        subprocess.run(
            [
                *compiler,
                *flags,
                "-std=c++17",
                "-D__PLUMED_HAS_" + feature + "=1",
                "-I" + str(base / "include/plumed"),
                str(root / name / "module_identity.cpp"),
                *(
                    [str(source / "extensions/tests/metadata.cpp")]
                    if name == "feature-a"
                    else []
                ),
                *[
                    str(root / (dependency + "." + soext))
                    for dependency in dependencies
                ],
                str(base / "lib" / ("libplumedKernel." + soext)),
                "-Wl,-rpath," + str(base / "lib"),
                "-o",
                str(root / (name + "." + soext)),
            ],
            check=True,
            timeout=120,
        )
        (root / (name + ".plumed")).write_text(
            (root / name / (name + ".plumed")).read_text()
        )

    def query(module, feature, expected, load=True):
        command = [program] + (["--load-module=feature_b"] if load else [])
        result = subprocess.run(
            [*command, "modules", "--module", module, "--has-feature", feature, "-q"],
            env=env,
            check=False,
            timeout=30,
        )
        assert result.returncode == expected, (module, feature, result.returncode)

    # Builtin queries return exactly the kernel vector.
    baseline = subprocess.check_output(
        [program, "modules", "--module", "tools", "--list"], env=env, text=True
    )
    aggregate = subprocess.check_output(
        [program, "modules", "--list"], env=env, text=True
    )
    assert "tools" in aggregate.split()
    for feature in baseline.split():
        query("tools", feature, 0)
        query("feature-a", feature, 1)
    # A hyphenated name and its underscore spelling have distinct native symbols.
    query("feature_a", "test_underscore", 1)
    isolated = subprocess.run(
        [
            program,
            "--load-module=feature-a",
            "--load-module=feature_a",
            "modules",
            "--module",
            "feature_a",
            "--has-feature",
            "test_underscore",
            "-q",
        ],
        env=env,
        check=False,
        timeout=30,
    )
    assert isolated.returncode == 0
    query("feature-a", "test_underscore", 1)
    query("feature-a", "test_alpha", 0)
    query("feature_b", "test_beta", 0)
    query("feature_b", "test_alpha", 1)
    query("feature-a", "test_beta", 1)
    query("tools", "test_alpha", 1)
    query("missing", "test_alpha", 1)
    query("feature-a", "test_alpha", 1, load=False)
    subprocess.run(
        [
            program,
            "--load-module=feature_b",
            "modules",
            "--has-feature",
            "test_alpha",
            "test_beta",
            "-q",
        ],
        env=env,
        check=True,
        timeout=30,
    )
    # The same compiled modules must also be discoverable through eager loading,
    # including their native dependency and distinct hyphen/underscore names.
    subprocess.run(
        [
            program,
            "modules",
            "--has",
            "feature-a",
            "feature_a",
            "feature_b",
            "-q",
        ],
        env=dict(env, PLUMED_AUTOLOAD="1"),
        check=True,
        timeout=30,
    )

    # All inquiry clients must reflect the selected runtime context, including
    # native dependencies, with logical names rather than image-address keys.
    def metadata(*arguments, load=True, eager=False):
        return subprocess.run(
            [
                program,
                "--no-mpi",
                *(["--load-module=feature_b"] if load else []),
                *arguments,
            ],
            env=dict(env, PLUMED_AUTOLOAD="1" if eager else "0"),
            check=True,
            text=True,
            capture_output=True,
            timeout=30,
        )

    before = metadata("gentemplate", "--list", load=False).stderr.split()
    assert "METADATA_ACTION" not in before
    for eager in (False, True):
        listed = metadata(
            "gentemplate", "--list", load=not eager, eager=eager
        ).stderr.split()
        assert "METADATA_ACTION" in listed, listed
        assert not any(":" in name for name in listed), listed
        manual = metadata(
            "manual",
            "--action",
            "METADATA_ACTION",
            "--vim",
            load=not eager,
            eager=eager,
        )
        assert manual.stdout.startswith("METADATA_ACTION,")
        assert "metadata_tool" in manual.stderr.split()
        assert not any(name.startswith("0x") for name in manual.stderr.split())
        assert (
            "[VALUE]"
            in metadata(
                "gentemplate",
                "--action",
                "METADATA_ACTION",
                "--include-optional",
                load=not eager,
                eager=eager,
            ).stdout
        )
        document = json.loads(metadata("gen_json", load=not eager, eager=eager).stdout)
        assert "METADATA_ACTION" in document
        assert "metadata_tool" in document["cltools"]
        metadata("metadata_tool", "--probe", load=not eager, eager=eager)
        destination = root / ("vim-eager" if eager else "vim-explicit")
        metadata("gen_vim", "--outdir", str(destination), load=not eager, eager=eager)
        assert (
            'b:plumedDictionary["METADATA_ACTION"]'
            in (destination / "syntax/plumed.vim").read_text()
        )
        assert (destination / "help/METADATA_ACTION.txt").is_file()
    # Real Bash completion must carry explicit LOAD options into its metadata
    # query, and expose the modules command and its presence/feature switches.
    completion_bin = root / "completion bin"
    completion_bin.mkdir()
    (completion_bin / "plumed-renamed").symlink_to(program)
    completion_env = dict(
        env,
        PATH=os.pathsep.join(
            (str(completion_bin), str(base / "bin"), os.environ["PATH"])
        ),
    )
    # Exercise quoted library paths, including characters that must not be eval'd.
    quoted_library = root / ("module path $literal." + soext)
    quoted_library.symlink_to(root / ("feature-a." + soext))
    for words, expected in (
        (["plumed", "--"], "--load-module"),
        (["plumed", "modules", "--"], "--has-feature"),
        (["plumed", "--load-module", "feature_b", "metadata_tool", "--"], "--probe"),
        (["plumed", "--load-module=feature_b", "metadata_tool", "--"], "--probe"),
        (
            ["plumed", "--load-module", "=", "feature_b", "metadata_tool", "--"],
            "--probe",
        ),
        (["plumed", "--load", str(quoted_library), "metadata_tool", "--"], "--probe"),
        (["plumed", "--load=" + str(quoted_library), "metadata_tool", "--"], "--probe"),
        (["plumed", "--load-module", "feature_b", "meta"], "metadata_tool"),
        (
            [
                "plumed",
                "--load-module",
                "feature-a",
                "--load-module",
                "feature_b",
                "metadata_tool",
                "--",
            ],
            "--probe",
        ),
        (
            ["plumed-renamed", "--load-module", "feature_b", "metadata_tool", "--"],
            "--probe",
        ),
        (
            [
                str(completion_bin / "plumed-renamed"),
                "--load-module",
                "feature_b",
                "metadata_tool",
                "--",
            ],
            "--probe",
        ),
        (["plumed", "--load-module", "missing-module", "meta"], None),
        (["plumed", "driver", "--load", str(root / "missing.so"), "--"], "--plumed"),
        (["plumed", "driver", "--load=" + str(root / "missing.so"), "--"], "--plumed"),
        (["plumed", "driver", "--load-module", "missing-module", "--"], "--plumed"),
        (
            [
                "plumed",
                "--load-module=feature_b",
                "driver",
                "--load-module=missing-module",
                "--",
            ],
            "--plumed",
        ),
    ):
        for setup in (
            'source "$1"',
            # The unchanged profile snippet, using the executable being tested.
            '_plumed() { eval "$('
            + shlex.quote(words[0])
            + ' --no-mpi completion 2>/dev/null)"; }',
        ):
            script = (
                setup
                + '\nshift\nCOMP_WORDS=("$@")\nCOMP_CWORD=$((${#COMP_WORDS[@]}-1))\n_plumed\nprintf "%s\\n" "${COMPREPLY[@]}"'
                # A second completion must not retain the guard or loaded tools.
                + "\n[[ ${_plumed_completion_reloaded:-unset} == unset ]] || exit 1"
                + '\nCOMP_WORDS=("${COMP_WORDS[0]}" meta)\nCOMP_CWORD=1\n_plumed'
                + '\n[[ " ${COMPREPLY[*]} " != *" metadata_tool "* ]]'
            )
            result = subprocess.run(
                [
                    "bash",
                    "-c",
                    script,
                    "completion-test",
                    str(source / "src/lib/bash.completion"),
                    *words,
                ],
                env=completion_env,
                check=True,
                text=True,
                capture_output=True,
                timeout=30,
            )
            if expected is None:
                assert not result.stdout.strip(), (words, result.stdout, result.stderr)
            else:
                assert expected in result.stdout.split(), (
                    words,
                    result.stdout,
                    result.stderr,
                )

    from completion import check_bash

    for bash in args.bash or [shutil.which("bash")]:
        check_bash(bash, program, root, dict(env, TEST_SOEXT=soext))
print("Per-module kernel/extension feature isolation passed")
