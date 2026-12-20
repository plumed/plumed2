#!/usr/bin/env bash
# Build the selected serial or MPI sander executable.
set -euo pipefail

source_dir=${1:?Usage: build-amber.sh SOURCE BUILD}
build_dir=${2:?Usage: build-amber.sh SOURCE BUILD}
engine_mode=${MD_ENGINE_MODE:-mpi}
fortran_provider=${MD_PLUMED_MPI_FORTRAN:-false}
if [[ "$engine_mode" == mpi ]]; then
  : "${MD_MPIFC:?Set MD_MPIFC to the selected MPI Fortran wrapper}"
  mpi=TRUE
  target=sander.MPI
elif [[ "$engine_mode" == serial ]]; then
  mpi=FALSE
  target=sander
else
  echo "Unsupported MD_ENGINE_MODE: $engine_mode" >&2
  exit 2
fi

# MPI discovery must probe the same compilers that build Amber, including the
# Fortran module ABI. This also supports conda wrappers whose default driver
# names are unavailable outside their original build environment.
if [[ "$engine_mode" == mpi ]]; then
  export MPICH_CC="${CC:-cc}" MPICH_CXX="${CXX:-c++}" MPICH_FC="${FC:-gfortran}"
  export OMPI_CC="$MPICH_CC" OMPI_CXX="$MPICH_CXX" OMPI_FC="$MPICH_FC"
fi

cmake_args=(
  "-DCMAKE_C_COMPILER=${CC:-cc}"
  "-DCMAKE_CXX_COMPILER=${CXX:-c++}"
  "-DCMAKE_Fortran_COMPILER=${FC:-gfortran}"
  -DCOMPILER=MANUAL "-DMPI=$mpi" -DCUDA=FALSE
  -DBUILD_PYTHON=FALSE -DCHECK_UPDATES=FALSE -DINSTALL_TESTS=FALSE
  -DDOWNLOAD_MINICONDA=FALSE -DFORCE_DISABLE_LIBS=boost
  -DTRUST_SYSTEM_LIBS=TRUE -DCMAKE_BUILD_TYPE=Release
  "-DCMAKE_INSTALL_PREFIX=$build_dir/install"
)
if [[ "$engine_mode" == mpi && "$fortran_provider" == true ]]; then
  # This CI variant uses Open MPI's libraries directly for Amber's C and C++
  # dependencies. The PLUMED provider is compiled with the Fortran sources.
  mpi_libdir=$(pkg-config --variable=libdir ompi)
  mpi_incdir=$(pkg-config --variable=includedir ompi)
  read -r -a mpi_fortran_includes <<< "$("$MD_MPIFC" --showme:incdirs)"
  mpi_fortran_incdir=$(IFS=';'; printf '%s' "$mpi_incdir;$mpi_libdir;${mpi_fortran_includes[*]}")
  case $(uname -s) in
    Darwin) mpi_suffix=dylib ;;
    *) mpi_suffix=so ;;
  esac

  export MPICC=/usr/bin/false MPICXX=/usr/bin/false
  cmake_args+=(
    -DPLUMED_MPIW_FORTRAN=ON -DMPI_SKIP_COMPILER_WRAPPER=TRUE
    -DMPI_C_LIB_NAMES=mpi -DMPI_CXX_LIB_NAMES=mpi
    '-DMPI_Fortran_LIB_NAMES=mpi_usempif08;mpi_usempi_ignore_tkr;mpi_mpifh;mpi'
    "-DMPI_C_ADDITIONAL_INCLUDE_DIRS=$mpi_incdir"
    "-DMPI_CXX_ADDITIONAL_INCLUDE_DIRS=$mpi_incdir"
    "-DMPI_Fortran_ADDITIONAL_INCLUDE_DIRS=$mpi_fortran_incdir"
  )
  for library in mpi mpi_usempif08 mpi_usempi_ignore_tkr mpi_mpifh; do
    cmake_args+=("-DMPI_${library}_LIBRARY=$mpi_libdir/lib$library.$mpi_suffix")
  done
elif [[ "$engine_mode" == mpi ]]; then
  : "${MD_MPICC:?Set MD_MPICC to the selected MPI C wrapper}"
  : "${MD_MPICXX:?Set MD_MPICXX to the selected MPI C++ wrapper}"
  cmake_args+=("-DMPI_C_COMPILER=$MD_MPICC"
    "-DMPI_CXX_COMPILER=$MD_MPICXX" "-DMPI_Fortran_COMPILER=$MD_MPIFC")
fi

cmake -S "$source_dir" -B "$build_dir" \
  "${cmake_args[@]}"
if [[ "$engine_mode" == mpi && "$fortran_provider" == true ]]; then
  if grep -E '^MPI_(C|CXX)_COMPILER:[^=]*=.+$' "$build_dir/CMakeCache.txt" | grep -v -- '-NOTFOUND$'; then
    echo "Unexpected MPI C or C++ compiler wrapper in the Fortran provider build" >&2
    exit 1
  fi
  if ! grep -qx 'PLUMED_MPIW_FORTRAN:BOOL=ON' "$build_dir/CMakeCache.txt"; then
    echo "The Fortran provider option was not set. Apply the Fortran sander patch before building." >&2
    exit 1
  fi
fi
cmake --build "$build_dir" --target "$target" --parallel "${MD_BUILD_JOBS:-4}"
