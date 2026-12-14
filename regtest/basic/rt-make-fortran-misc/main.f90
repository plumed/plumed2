! Fortran functions of the wrapper not used by the other tests: objects that are not valid,
! validity checks and the typed interface with short and long integers.
PROGRAM main
  USE PLUMED_MODULE
  USE ISO_C_BINDING
  IMPLICIT NONE
  CHARACTER(kind=C_CHAR,len=32) :: p,q
  INTEGER(C_INT) :: valid,natoms
  INTEGER(C_SHORT) :: s,sv(2)
  INTEGER(C_LONG) :: l,lv(2)
  open(unit=10,file="output",status='new')

  call plumed_f_create_invalid(q)
  call plumed_f_valid(q,valid)
  write(10,"(A,I2)") "invalid object valid:",valid
  call plumed_f_finalize(q)

  call plumed_f_create(p)
  call plumed_f_valid(p,valid)
  write(10,"(A,I2)") "object valid:",valid
  natoms=2
  call plumed_f_cmd(p,"setNatoms"//char(0),natoms)
  call plumed_f_cmd(p,"setLogFile"//char(0),"/dev/null"//char(0))
! init does not use its argument: any type can be passed
  s=1
  call plumed_f_cmd(p,"init"//char(0),s)
  call plumed_f_finalize(p)

  call plumed_f_create(p)
  call plumed_f_cmd(p,"setLogFile"//char(0),"/dev/null"//char(0))
  sv=1
  call plumed_f_cmd(p,"init"//char(0),sv)
  call plumed_f_finalize(p)

  call plumed_f_create(p)
  call plumed_f_cmd(p,"setLogFile"//char(0),"/dev/null"//char(0))
  l=1
  call plumed_f_cmd(p,"init"//char(0),l)
  call plumed_f_finalize(p)

  call plumed_f_create(p)
  call plumed_f_cmd(p,"setLogFile"//char(0),"/dev/null"//char(0))
  lv=1
  call plumed_f_cmd(p,"init"//char(0),lv)
  call plumed_f_finalize(p)

  write(10,"(A)") "done"
  close(10)
END PROGRAM main
