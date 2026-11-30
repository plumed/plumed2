#!/bin/sh
set -eu
test_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
source_root=$(CDPATH= cd -- "$test_dir/../../.." && pwd)
build_dir="$source_root/.tmp/wrapper-scalar-check"
compiler=${CXX:-c++}
mkdir -p "$build_dir/include"
ln -sfn "$source_root/src" "$build_dir/include/plumed"
for language in c++98 c++11 c++17; do
  "$compiler" -x c++ -std="$language" -pedantic-errors -Wall -Wextra -Werror \
    -Wno-unknown-pragmas -Wno-unused-parameter -I "$build_dir/include" \
    "$test_dir/scalar.cpp.in" -o "$build_dir/check-$language"
  "$build_dir/check-$language"
done
