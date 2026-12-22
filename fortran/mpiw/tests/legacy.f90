program legacy
  use, intrinsic :: iso_c_binding
  use plumed_module, only: typed_cmd => plumed_f_cmd, typed_gcmd => plumed_f_gcmd
  use plumed_mpiw_provider, only: plumed_f_mpi_implementation
  use test_system
  implicit none
  character(kind=c_char, len=32) :: handle = ''
  character(len=12) :: mode
  character(kind=c_char, len=32), target :: distance = 'd: DISTANCE ATOMS=1,2 NOPBC'//c_null_char
  character(kind=c_char, len=32), target :: restraint = 'RESTRAINT ARG=d AT=1 KAPPA=1'//c_null_char
  integer(c_int), target :: n, step = 0
  real(c_double), target :: timestep = 1
  integer :: status

  interface
    subroutine plumed_f_cmd(handle, key, value) bind(C)
      import c_char, c_ptr
      character(kind=c_char), intent(in) :: handle(*), key(*)
      type(c_ptr), value :: value
    end subroutine

    subroutine plumed_f_gcmd(key, value) bind(C)
      import c_char, c_ptr
      character(kind=c_char), intent(in) :: key(*)
      type(c_ptr), value :: value
    end subroutine
  end interface

  call start_mpi()
  call get_command_argument(1, mode)
  if (index(mode, 'global') == 1) then
    call plumed_f_gcreate()
  else
    call plumed_f_create(handle)
  end if
  select case (mode)
  case ('typed')
    call typed_cmd(handle, 'injectMPIImplementation'//c_null_char, plumed_f_mpi_implementation())
  case ('globaltyped')
    call typed_gcmd('injectMPIImplementation'//c_null_char, plumed_f_mpi_implementation())
  case default
    if (index(mode, 'global') == 1) then
      call plumed_f_ginject_mpi_provider(status)
    else
      call plumed_f_inject_mpi_provider(handle, status)
    end if
    call require(status == 1, 'legacy injection failed')
  end select
  call cmd('setMPIFComm', c_loc(comm))
  n = natoms
  call cmd('setNatoms', c_loc(n))
  call cmd('setTimestep', c_loc(timestep))
  call cmd('init', c_null_ptr)
  call cmd('readInputLine', c_loc(distance(1:1)))
  call cmd('readInputLine', c_loc(restraint(1:1)))
  call cmd('setAtomsNlocal', c_loc(local))
  call cmd('setAtomsGatindex', c_loc(indices(1)))
  call cmd('setStep', c_loc(step))
  if (index(mode, 'ptr') /= 0) then
    call cmd('setBox', c_loc(box(1,1)))
    call cmd('setPositions', c_loc(positions(1,1)))
    call cmd('setForces', c_loc(forces(1,1)))
    call cmd('setVirial', c_loc(virial(1,1)))
    call cmd('setMasses', c_loc(masses(1)))
    call cmd('setCharges', c_loc(charges(1)))
  else
    call pass_legacy_arrays(handle, index(mode, 'global') == 1)
  end if
  call cmd('calc', c_null_ptr)
  call cmd('getBias', c_loc(bias))
  call check_result()
  if (index(mode, 'global') == 1) then
    call plumed_f_gfinalize()
  else
    call plumed_f_finalize(handle)
  end if
  call finish_mpi()

contains

  subroutine cmd(key, value)
    character(kind=c_char, len=*), intent(in) :: key
    type(c_ptr), value :: value
    if (index(mode, 'global') == 1) then
      call plumed_f_gcmd(key//c_null_char, value)
    else
      call plumed_f_cmd(handle, key//c_null_char, value)
    end if
  end subroutine

end program legacy
