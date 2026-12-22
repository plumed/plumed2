all: plumed.f90 plumed_f08.f90 mpiw/plumed_mpiw_provider.f90

plumed.f90: plumed.f90.template defs.fypp
	fypp plumed.f90.template > plumed.f90

plumed_f08.f90: plumed_f08.f90.template defs.fypp
	fypp plumed_f08.f90.template > plumed_f08.f90

mpiw/plumed_mpiw_provider.f90: mpiw/generate_fortran_provider.py mpiw/fortran_provider.f90.in \
    mpiw/plumed_mpiw_legacy.f90.in ../src/mpiwrap/mpiwrap.cpp ../src/mpiwrap/provider-abi.h.in \
    ../src/mpiwrap/argument-metadata.json ../src/mpiwrap/constant-metadata.json
	python3 mpiw/generate_fortran_provider.py $@
