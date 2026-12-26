! Pass ordinary arrays to the external Fortran entry points as MD hosts do.
! The same storage stays live until the host finishes the calculation.
subroutine pass_legacy_arrays(handle, global)
  use test_system, only: box, positions, forces, virial, masses, charges
  implicit none
  character(len=32), intent(in) :: handle
  logical, intent(in) :: global

  ! Model the by-reference array calls in this translation unit. Sequence
  ! association allows both vectors and matrices to use the same interface.
  interface
    subroutine plumed_f_cmd(handle, key, values)
      use, intrinsic :: iso_c_binding, only: c_double
      character(len=*), intent(in) :: handle, key
      real(c_double) :: values(*)
    end subroutine

    subroutine plumed_f_gcmd(key, values)
      use, intrinsic :: iso_c_binding, only: c_double
      character(len=*), intent(in) :: key
      real(c_double) :: values(*)
    end subroutine
  end interface

  if (global) then
    call plumed_f_gcmd('setBox'//char(0), box)
    call plumed_f_gcmd('setPositions'//char(0), positions)
    call plumed_f_gcmd('setForces'//char(0), forces)
    call plumed_f_gcmd('setVirial'//char(0), virial)
    call plumed_f_gcmd('setMasses'//char(0), masses)
    call plumed_f_gcmd('setCharges'//char(0), charges)
  else
    call plumed_f_cmd(handle, 'setBox'//char(0), box)
    call plumed_f_cmd(handle, 'setPositions'//char(0), positions)
    call plumed_f_cmd(handle, 'setForces'//char(0), forces)
    call plumed_f_cmd(handle, 'setVirial'//char(0), virial)
    call plumed_f_cmd(handle, 'setMasses'//char(0), masses)
    call plumed_f_cmd(handle, 'setCharges'//char(0), charges)
  end if
end subroutine pass_legacy_arrays
