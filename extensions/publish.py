"""Publish a staged native installation with rollback on file errors."""

import fcntl
import os
import shutil
import signal
import subprocess
import sys
import tempfile
from pathlib import Path


def files_below(directory):
    for path in directory.rglob("*"):
        if path.is_symlink() or path.is_file():
            yield path


def obsolete_files(libdir, headers, program):
    root = Path(__file__).resolve().parents[1]
    cleaner = root / "src/maketools/remove-native-extensions"
    records = subprocess.check_output(
        ["sh", cleaner, libdir, headers, program, "--list"], text=True
    ).splitlines()
    roots = {"lib": libdir, "include": headers}
    for record in records:
        section, relative = record.split("/", 1)
        yield roots[section] / relative


def publish(updates, user_docs):
    workdirs = {}
    changes = []
    cleanup = True
    try:
        for target, source in updates.items():
            exists = target.is_symlink() or target.exists()
            if source is None and not exists:
                continue
            if target != user_docs and target.is_dir() and not target.is_symlink():
                raise IsADirectoryError(f"cannot install a file over {target}")
            parent = target.parent
            parent.mkdir(parents=True, exist_ok=True)
            if parent not in workdirs:
                workdirs[parent] = Path(
                    tempfile.mkdtemp(prefix=".plumed-install-", dir=parent)
                )
            work = workdirs[parent]
            replacement = work / "new"
            if source is not None and source.is_dir() and not source.is_symlink():
                shutil.copytree(source, replacement, symlinks=True)
            elif source is not None:
                shutil.copy2(source, replacement, follow_symlinks=False)
            backup = work / f"old-{len(changes)}" if exists else None
            changes.append((target, backup))
            if backup is not None:
                os.replace(target, backup)
            if source is not None:
                os.replace(replacement, target)
    except BaseException as error:
        failures = []
        for target, backup in reversed(changes):
            try:
                if backup is not None and (backup.exists() or backup.is_symlink()):
                    if target.is_dir() and not target.is_symlink():
                        os.replace(target, backup.with_name("discarded-docs"))
                    os.replace(backup, target)
                elif backup is None:
                    if target.is_dir() and not target.is_symlink():
                        shutil.rmtree(target)
                    else:
                        target.unlink(missing_ok=True)
            except OSError as rollback_error:
                failures.append(str(rollback_error))
        if failures:
            cleanup = False
            directories = ", ".join(map(str, workdirs.values()))
            raise RuntimeError(
                f"installation failed: {error}; rollback failed: {'; '.join(failures)}. "
                f"Backups are in {directories}"
            ) from error
        raise
    finally:
        if cleanup:
            for directory in workdirs.values():
                try:
                    shutil.rmtree(directory)
                except OSError as error:
                    print(
                        f"Could not remove install backups at {directory}: {error}",
                        file=sys.stderr,
                    )


def install(stage, destdir, libdir, includedir, htmldir, program):
    if not stage.is_dir():
        raise FileNotFoundError(f"missing installation stage {stage}")
    destination = Path(destdir or "/").resolve()

    def relative(path):
        return Path(os.path.normpath(path)).relative_to("/")

    libdir = destination / relative(libdir)
    headers = destination / relative(includedir) / program
    user_docs = relative(htmldir) / "user-doc"
    staged_docs = stage / user_docs
    docs = destination / user_docs
    manifest = libdir / f".{program}-native-extensions"
    libdir.mkdir(parents=True, exist_ok=True)
    lock = os.open(libdir, os.O_RDONLY)
    try:
        fcntl.flock(lock, fcntl.LOCK_EX)
        updates = {
            destination / source.relative_to(stage): source
            for source in sorted(files_below(stage))
            if source != staged_docs and staged_docs not in source.parents
        }
        new_manifest = updates.pop(manifest, None)
        for target in obsolete_files(libdir, headers, program):
            updates.setdefault(target, None)
        updates[docs] = staged_docs if staged_docs.exists() else None
        updates[manifest] = new_manifest
        publish(updates, docs)
    finally:
        os.close(lock)
    print(f"Installed {program} from the validated stage.")


def interrupted(signum, _frame):
    raise InterruptedError(f"received signal {signum}")


if __name__ == "__main__":
    signal.signal(signal.SIGTERM, interrupted)
    try:
        install(Path(sys.argv[1]), *sys.argv[2:])
    except (OSError, RuntimeError, subprocess.SubprocessError) as error:
        sys.exit(f"PLUMED installation failed: {error}")
