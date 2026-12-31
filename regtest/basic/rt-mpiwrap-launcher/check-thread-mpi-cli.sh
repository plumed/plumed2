#!/usr/bin/env bash
set -euo pipefail

if [[ $# != 1 || ! -x $1 ]]; then
  echo "usage: $0 /path/to/plumed-cli" >&2
  exit 2
fi

plumed=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
tmp=$(mktemp -d "${TMPDIR:-/tmp}/mpiwrap-cli.XXXXXX")
trap 'rm -rf "$tmp"' EXIT

cat > "$tmp/plumed.dat" <<'EOF'
UNITS LENGTH=A ENERGY=kcal/mol TIME=ps
EOF

"$plumed" --has-thread-mpi
for ranks in 1 2 4; do
  (cd "$tmp" && "$plumed" --tmpi-threads "$ranks" driver \
    --plumed plumed.dat --noatoms --multi "$ranks" --timestep 1 \
    --trajectory-stride 1 >"driver.$ranks.out" 2>"driver.$ranks.err")
done

# Check both entry points and command-line precedence over the environment.
(cd "$tmp" && PLUMED_TMPI_WAIT=yield "$plumed" --tmpi-threads 2 driver \
  --plumed plumed.dat --noatoms --multi 2 --timestep 1 --trajectory-stride 1 >yield.out 2>yield.err)
(cd "$tmp" && PLUMED_TMPI_WAIT=invalid "$plumed" --tmpi-threads 2 --tmpi-wait spin driver \
  --plumed plumed.dat --noatoms --multi 2 --timestep 1 --trajectory-stride 1 >spin.out 2>spin.err)
(cd "$tmp" && PLUMED_TMPI_WAIT=invalid "$plumed" driver \
  --plumed plumed.dat --noatoms --timestep 1 --trajectory-stride 1 >serial.out 2>serial.err)
invalid_status=0
(cd "$tmp" && PLUMED_TMPI_WAIT=invalid "$plumed" --tmpi-threads 2 driver \
  --plumed plumed.dat --noatoms --multi 2 --timestep 1 --trajectory-stride 1 >invalid.out 2>invalid.err) || invalid_status=$?
if [[ $invalid_status != 1 ]]; then
  echo "expected exit status 1 for an invalid PLUMED_TMPI_WAIT, got $invalid_status" >&2
  exit 1
fi
grep -q "PLUMED_TMPI_WAIT must be spin or yield" "$tmp/invalid.err"
if "$plumed" --tmpi-wait=yield --has-thread-mpi >"$tmp/wait.out" 2>"$tmp/wait.err"; then
  echo "launcher accepted --tmpi-wait without --tmpi-threads" >&2
  exit 1
fi
grep -q -- "--tmpi-wait requires --tmpi-threads" "$tmp/wait.err"

# Benchmark uses the same generic launcher and exercises atom distribution.
cat > "$tmp/benchmark.dat" <<'EOF'
d: DISTANCE ATOMS=1,2
RESTRAINT ARG=d AT=1 KAPPA=1
PRINT ARG=d FILE=benchmark.colvar STRIDE=1
EOF
for ranks in 1 2 4; do
  mkdir "$tmp/benchmark.$ranks"
  cp "$tmp/benchmark.dat" "$tmp/benchmark.$ranks/plumed.dat"
  (cd "$tmp/benchmark.$ranks" && "$plumed" --tmpi-threads "$ranks" benchmark \
    --natoms 32 --nsteps 5 --domain-decomposition >benchmark.out 2>benchmark.err)
done
python3 - "$tmp" <<'PYTHON'
import math
from pathlib import Path
import sys

root = Path(sys.argv[1])
reference = None
for ranks in (1, 2, 4):
    lines = (root / f"benchmark.{ranks}" / "benchmark.colvar").read_text().splitlines()
    rows = [[float(x) for x in line.split()] for line in lines if not line.startswith("#")]
    if len(rows) != 5 or any(not math.isfinite(x) for row in rows for x in row):
        raise SystemExit(f"invalid benchmark output with {ranks} ranks")
    if reference is not None and rows != reference:
        raise SystemExit(f"benchmark output differs with {ranks} ranks")
    reference = rows
PYTHON

if (cd "$tmp" && "$plumed" --tmpi-threads 1 driver \
    --plumed plumed.dat --noatoms --multi 2 >mismatch.out 2>mismatch.err); then
  echo "launcher accepted a rank count inconsistent with driver --multi" >&2
  exit 1
fi
grep -q "invalid number of processes for multi environment" "$tmp/mismatch.err"

if (cd "$tmp" && "$plumed" --tmpi-threads 2 --no-mpi driver \
    >"conflict.out" 2>"conflict.err"); then
  echo "launcher accepted a contradictory --no-mpi option" >&2
  exit 1
fi
grep -q -- "--tmpi-threads cannot be combined with --mpi or --no-mpi" "$tmp/conflict.err"

cat > "$tmp/chdir.dat" <<'EOF'
UNITS LENGTH=A ENERGY=kcal/mol TIME=ps
PLUMED FILE=guest.dat CHDIR=thread-mpi-directory
EOF
cat > "$tmp/guest.dat" <<'EOF'
UNITS LENGTH=A ENERGY=kcal/mol TIME=ps
EOF
if (cd "$tmp" && "$plumed" --tmpi-threads 2 driver \
    --plumed chdir.dat --noatoms --multi 2 --timestep 1 \
    --trajectory-stride 1 >chdir.out 2>chdir.err); then
  echo "thread-MPI unexpectedly accepted PLUMED CHDIR" >&2
  exit 1
fi
grep -q "CHDIR is not supported while a thread-MPI runtime is active" "$tmp/chdir.err"
test ! -e "$tmp/thread-mpi-directory"

# An error on one rank stops all of them: replica 0 would otherwise wait
# forever in ENSEMBLE for replica 1, whose input is wrong
mkdir "$tmp/failure"
cat > "$tmp/failure/traj.xyz" <<'EOF'
2
10 10 10
X 0 0 0
X 1 0 0
2
10 10 10
X 0 0 0
X 1.5 0 0
EOF
cat > "$tmp/failure/failure.0.dat" <<'EOF'
d: DISTANCE ATOMS=1,2
e: ENSEMBLE ARG=d
PRINT ARG=e.d FILE=colvar
EOF
cat > "$tmp/failure/failure.1.dat" <<'EOF'
d: DISTANCE ATOMS=1,2
WRONG_ACTION
EOF
status=0
(cd "$tmp/failure" && timeout 120 "$plumed" --tmpi-threads 2 driver \
    --plumed failure.dat --ixyz traj.xyz --multi 2 >failure.out 2>failure.err) || status=$?
if ((status==0 || status==124)); then
  echo "thread-MPI did not stop after an error on one rank (exit status $status)" >&2
  exit 1
fi
grep -q "PLUMED thread-MPI rank 1 failed: stopping all the ranks" "$tmp/failure/failure.err"

# A tool can also fail by returning a nonzero status instead of throwing.
# Rank 0 waits in a collective while rank 1 returns 7.
cp "$(dirname "$0")/return-status.cpp.in" "$tmp/return-status.cpp"
(cd "$tmp" && "$plumed" mklib return-status.cpp >mklib.out 2>mklib.err)
library="$tmp/return-status.so"
if [[ ! -f $library ]]; then library="$tmp/return-status.dylib"; fi
test -f "$library"
status=0
(cd "$tmp" && timeout 120 "$plumed" --tmpi-threads 2 --load "$library" \
  return-status-probe >return-status.out 2>return-status.err) || status=$?
if ((status==0 || status==124)); then
  echo "thread-MPI did not stop after a nonzero rank return (exit status $status)" >&2
  exit 1
fi
grep -q "PLUMED thread-MPI rank 1 failed: stopping all the ranks" "$tmp/return-status.err"

echo "thread-MPI CLI launch, benchmark distribution, rank handoff, CHDIR guard and rank failures passed"
