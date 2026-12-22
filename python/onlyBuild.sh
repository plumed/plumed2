#!/bin/bash
set -e
#formatted with shfmt -ci -s -bn -i 2
#checked with shellcheck
unset CXX
unset CC
unset CFLAGS
unset CXXFLAGS
unset LDSHARED
export plumed_program_name=plumed
# plumed.c (generated from plumed.pyx and cplumed.pxd, see "make cythonize" in python/Makefile)
# is compiled directly, so cython is not needed and plumed.c is never modified by the build.
# Export plumed_force_cython=yes before calling this script to compile plumed.pyx instead.
export plumed_include_dir=../src/wrapper
while getopts ":v:k:p:" opt; do
  case $opt in
    v)
      export plumed_version=${OPTARG}
      ;;
    k)
      export plumed_default_kernel=${OPTARG}
      ;;
    p)
      python_bin=${OPTARG}
      ;;
    :) echo "Wrong inputs use -v for version, -k for kernel and -p for python exec" ;;
    \?) echo "Wrong inputs use -v for version, -k for kernel and -p for python exec" ;;
  esac
done
echo "plumed_version=${plumed_version}"
echo "plumed_default_kernel=${plumed_default_kernel}"
echo "python_bin=${python_bin}"
# --no-isolation: build with the setuptools of ${python_bin}, the one checked by configure,
# so that installing PLUMED never downloads anything.
# --skip-dependency-check: the build requirements in pyproject.toml are for the PyPI wheels;
# this build compiles the committed plumed.c and does not need Cython
# (with plumed_force_cython=yes, setup.py stops if Cython is not installed).
if ! "${python_bin}" -m build --wheel --no-isolation --skip-dependency-check .; then
  echo "ERROR: building the Python interface with ${python_bin} failed." >&2
  echo "It needs the packages build>=0.4, setuptools>=68 and wheel (and Cython with plumed_force_cython=yes): python -m pip install -U build setuptools wheel" >&2
  echo "Alternatively, configure PLUMED with --disable-python-wrapper." >&2
  exit 1
fi
# Extract the Python package together with its private compiled extension.
unzip -o ./dist/plumed-*.whl "plumed/*"
#some cleaning
rm -rf dist build
