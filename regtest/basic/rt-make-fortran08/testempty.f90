subroutine TESTEMPTY()
  use iso_c_binding
  use plumed_f08_module
  implicit none
  type(plumed) :: p
  type(plumed_error) :: error
  integer(c_int), target :: storage(2,2)
  storage=-17
  call p%cmd_ref("getApiVersion", storage(:0, :), error=error)
  if(error%code == 0) stop 1
  if(any(storage /= -17)) stop 2
  call p%cmd_ref("getApiVersion", storage(:, :0), error=error)
  if(error%code == 0) stop 3
  if(any(storage /= -17)) stop 4
  call p%finalize()
end subroutine TESTEMPTY
