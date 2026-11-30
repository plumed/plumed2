#!/bin/sh
set -eu
test_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
source_root=$(CDPATH= cd -- "$test_dir/../../.." && pwd)
build_dir="$PWD/wrapper-scalar-check"
mkdir -p "$build_dir/include"
ln -sfn "$source_root/src" "$build_dir/include/plumed"
cat "${1:?expected PLUMED compiler configuration}" > "$build_dir/Makefile"
cat >> "$build_dir/Makefile" <<'EOF'

.PHONY: scalar-check
scalar-check:
	$(CXX) -x c++ -std=$(SCALAR_LANGUAGE) -pedantic-errors -Wall -Wextra \
	  -Wno-unknown-pragmas -Wno-unused-parameter -I "$(SCALAR_INCLUDE)" \
	  "$(SCALAR_SOURCE)" -o "$(SCALAR_OUTPUT)"
EOF
for language in c++98 c++11 c++17; do
  "${PLUMED_MAKE:-make}" --no-print-directory -f "$build_dir/Makefile" scalar-check \
    SCALAR_LANGUAGE="$language" SCALAR_INCLUDE="$build_dir/include" \
    SCALAR_SOURCE="$test_dir/scalar.cpp.in" SCALAR_OUTPUT="$build_dir/check-$language"
  "$build_dir/check-$language"
done
