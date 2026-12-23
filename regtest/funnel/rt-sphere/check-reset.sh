#!/usr/bin/env bash
# Run with the configured PLUMED on PATH, as for the sphere regression test.
set -euo pipefail

test_dir=$(cd "$(dirname "$0")" && pwd)
scratch=$(mktemp -d "${TMPDIR:-/tmp}/plumed-sphere-reset.XXXXXX")
trap 'rm -rf -- "$scratch"' EXIT

mkdir -p "$scratch/regtest/funnel/rt-funnel" "$scratch/regtest/funnel/rt-sphere"
ln -s "$test_dir/../../scripts" "$scratch/regtest/scripts"
cp "$test_dir/../rt-funnel/"{small.trr,start.pdb} "$scratch/regtest/funnel/rt-funnel/"

cd "$scratch/regtest/funnel/rt-sphere"
cp "$test_dir/"{Makefile,config,plumed.dat,normalize-funnel-bias.sh,*.reference,*.reference.gz} .
make reset </dev/null
cmp BIAS.reference tmp/BIAS

make PLUMED_REGTEST_CLEAN=no </dev/null
if grep -Eq 'FAILURE|NOT_APPLICABLE|DEFERRED' report.txt; then
  exit 1
fi
