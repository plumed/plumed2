#!/usr/bin/env python3
"""Check that mismatched registrations and native imports fail before constructors."""

import argparse
import os
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from symbols import module_identity


def check_registration(base):
    darwin = sys.platform == "darwin"
    suffix = ".dylib" if darwin else ".so"
    compiler = shlex.split(os.environ.get("CXX", "c++"))
    shared_flags = ["-dynamiclib"] if darwin else ["-shared", "-fPIC"]
    base = base.resolve()
    plumed = base / "bin/plumed"
    kernel = base / "lib" / f"libplumedKernel{suffix}"
    environment = dict(os.environ, PLUMED_AUTOLOAD="0")
    build = subprocess.check_output(
        [plumed, "--module-build-id"], text=True, env=environment
    ).strip()
    wrong = "1" * 64 if build == "0" * 64 else "0" * 64

    with tempfile.TemporaryDirectory(prefix="plumed-extension-abi-") as directory:
        work = Path(directory)
        marker = work / "initialized"
        fixture = work / "module.cpp"
        fixture.write_text(
            "#include <cstdio>\n"
            f'__attribute__((constructor)) static void mark() {{ if (auto* f = std::fopen("{marker}", "w")) std::fclose(f); }}\n'
        )
        registration = work / "probe.plumed"
        identity = work / "identity.cpp"
        extension = work / f"probe{suffix}"
        environment["PLUMED_MODULE_PATH"] = str(work)
        command = [plumed, "--load-module=probe", "modules", "--has", "probe", "-q"]

        def compile_extension(build_id, *providers):
            identity.write_text(module_identity("probe", build_id))
            subprocess.run(
                [
                    *compiler,
                    *shared_flags,
                    "-I" + str(base / "include/plumed"),
                    identity,
                    fixture,
                    kernel,
                    *providers,
                    "-Wl,-rpath," + str(base / "lib"),
                    "-o",
                    extension,
                ],
                check=True,
            )

        def expect_failure(diagnostic):
            result = subprocess.run(
                command, env=environment, capture_output=True, text=True
            )
            assert result.returncode != 0, result
            assert diagnostic in result.stdout + result.stderr, result
            assert not marker.exists(), "an incompatible extension ran its constructor"

        compile_extension(build)
        registration.write_text(
            f"module probe\nbuild {build}\nlibrary {extension.name}\n"
        )
        subprocess.run(command, env=environment, check=True)
        assert marker.is_file()
        marker.unlink()

        registration.write_text(
            f"module probe\nbuild {wrong}\nlibrary {extension.name}\n"
        )
        expect_failure("was built for a different PLUMED base")

        # Keep a matching registration but replace the native provider with a
        # library at the same path lacking the imported symbol.
        registration.write_text(
            f"module probe\nbuild {build}\nlibrary {extension.name}\n"
        )
        shim = work / "shim.cpp"
        provider = work / f"provider{suffix}"
        link_identity = (
            f"-Wl,-install_name,{provider}" if darwin else f"-Wl,-soname,{provider}"
        )
        symbol = f"plumed_extension_abi_{wrong}"
        shim.write_text(f'extern "C" const char {symbol} = 1;\n')
        subprocess.run(
            [*compiler, *shared_flags, link_identity, shim, "-o", provider], check=True
        )
        compile_extension(wrong, provider)
        shim.write_text('extern "C" const char incompatible = 1;\n')
        subprocess.run(
            [*compiler, *shared_flags, link_identity, shim, "-o", provider], check=True
        )
        expect_failure(symbol)
    print(
        "Matching registration and both pre-constructor incompatibility checks passed."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, required=True)
    check_registration(parser.parse_args().base)
