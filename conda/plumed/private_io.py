"""Build and audit the base Conda kernel's private I/O dependencies."""

import argparse
import runpy
import shutil
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]
PRIVATE_IO = ROOT / "_private_io_bundle"


def check_pins(wheel_pins):
    template = (ROOT / "conda/plumed/meta.yaml.in").read_text()
    source_block = template.split("\nsource:\n", 1)[1].split("\nbuild:\n", 1)[0]
    conda_pins = {}
    for source in yaml.safe_load(source_block):
        if "url" in source:
            name = Path(source["folder"]).name
            if name in conda_pins:
                raise SystemExit(f"Duplicate Conda source pin for {name}")
            conda_pins[name] = (source["url"], source["sha256"])
    if conda_pins != wheel_pins:
        raise SystemExit("Conda and wheel private I/O source pins differ")


def build(recipe):
    # Use the same portable CMake settings as the wheel, with Conda's
    # activated toolchain and the sources already provided by conda-build.
    check_pins({name: pin[1:] for name, pin in recipe["LIBRARIES"].items()})
    licenses = recipe["LICENSE_FILES"]
    build_dir = PRIVATE_IO / "build"
    build_dir.mkdir(parents=True, exist_ok=True)
    for name, builder in recipe["BUILDERS"].items():
        source = ROOT / "_private_io_sources" / name
        builder("cmake", source, build_dir / name, PRIVATE_IO)
        destination = PRIVATE_IO / "licenses" / name
        destination.mkdir(parents=True, exist_ok=True)
        for filename in licenses[name]:
            shutil.copy2(source / filename, destination)


def finish(prefix, recipe):
    suffix = "dylib" if sys.platform == "darwin" else "so"
    recipe["audit_private_exports"](
        prefix / f"lib/libplumedKernel.{suffix}", ROOT, PRIVATE_IO
    )

    # Installed extensions and mklib use these flags to link to the kernel.
    # Strip the transient private archive and include paths from that interface.
    config = prefix / "lib/plumed/src/config"
    paths = [
        config / "compile_options.sh",
        config / "config.txt",
        *sorted((prefix / "lib/pkgconfig").glob("*.pc")),
    ]
    for path in paths:
        lines = []
        for line in path.read_text().splitlines():
            # Keep the quotes around shell assignments when their first or
            # last token is a private path.
            name, equal, value = line.partition("=")
            quote = value[:1]
            quoted_assignment = equal and quote in ("'", '"') and value.endswith(quote)
            if quoted_assignment:
                line = value[1:-1]
            words = []
            for word in line.split(" "):
                if str(PRIVATE_IO) in word:
                    key, equal, _ = word.partition("=")
                    if not equal or str(PRIVATE_IO) in key:
                        continue
                    word = key + equal
                words.append(word)
            cleaned = " ".join(words)
            if quoted_assignment:
                cleaned = f"{name}={quote}{cleaned}{quote}"
            lines.append(cleaned)
        path.write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--link-libraries", action="store_true")
    action.add_argument("--configure-kernel", action="store_true")
    action.add_argument("--finish", type=Path, metavar="PREFIX")
    args = parser.parse_args()
    recipe = runpy.run_path(str(ROOT / "python/build_dependencies.py"))
    if args.finish:
        finish(args.finish, recipe)
    elif args.link_libraries:
        print(" ".join(recipe["private_link_libraries"](PRIVATE_IO)))
    elif args.configure_kernel:
        recipe["configure_private_kernel"](ROOT)
    else:
        build(recipe)
