#!/usr/bin/env bash
# Regenerate the inputs of the fkeabf regtests: the 1D and 2D trajectories and, with a PLUMED that has the module, the
# restart test's state file.  usage: make_inputs.sh [plumed]
set -euo pipefail
cd "$(dirname "$0")"
PLUMED=${1:-plumed}
# a distance oscillating between 0.75 and 1.25 nm, with noise; 400 frames
python3 - << 'PY'
import math, random
random.seed(7)
with open("rt-fkeabf-1d/traj.xyz", "w") as f:
    for t in range(400):
        d = 1.0 + 0.25 * math.sin(2 * math.pi * t / 150.0) + 0.02 * random.gauss(0.0, 1.0)
        f.write(f"2\n10.0 10.0 10.0\nX 0.0 0.0 0.0\nX {d:.10f} 0.0 0.0\n")
# two dihedrals: phi turns through two periods, psi stays near 0 (so the gauge on phi acts); 300 frames
random.seed(11)
with open("rt-fkeabf-2d-periodic/traj.xyz", "w") as f:
    for t in range(300):
        phi = -math.pi + 4 * math.pi * t / 300 + 0.05 * random.gauss(0.0, 1.0)
        psi = 0.3 * math.sin(2 * math.pi * t / 100) + 0.05 * random.gauss(0.0, 1.0)
        f.write("8\n10.0 10.0 10.0\n")
        for x0, th in ((0.0, phi), (3.0, psi)):
            for x, y, z in ((1.0, 0.0, 0.0), (0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (math.cos(th), math.sin(th), 1.0)):
                f.write(f"X {x + x0:.6f} {y:.6f} {z:.6f}\n")
PY
tail -n +$((200 * 4 + 1)) rt-fkeabf-1d/traj.xyz > rt-fkeabf-restart/traj.xyz
# the restart state: the restart input without RESTART, on frames 0-200
tmp=$(mktemp -d "${TMPDIR:-/tmp}/fkeabf-inputs.XXXXXX"); trap 'rm -rf "$tmp"' EXIT
head -n $((201 * 4)) rt-fkeabf-1d/traj.xyz > "$tmp/first.xyz"
cp rt-fkeabf-restart/fkeabf.inc "$tmp/"
(cd "$tmp" && "$PLUMED" --no-mpi driver --plumed fkeabf.inc --ixyz first.xyz --timestep 0.01 > log 2>&1)
grep -q "^# Written at step 200$" "$tmp/fk.state.dat" || { cat "$tmp/log" >&2; echo "unexpected state file" >&2; exit 1; }
cp "$tmp/fk.state.dat" rt-fkeabf-restart/fk.state.dat
echo "inputs written"
