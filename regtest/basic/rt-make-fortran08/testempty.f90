subroutine TESTEMPTY()
  use iso_c_binding
  use plumed_f08_module
  implicit none
  type(plumed) :: p
  type(plumed_error) :: error, copied
  integer(c_int), target :: storage(2,2)
  storage=-17
  call p%cmd_ref("getApiVersion", storage(:0, :), error=error)
  if(error%code == 0) stop 1
  if(any(storage /= -17)) stop 2
  call p%cmd_ref("getApiVersion", storage(:, :0), error=error)
  if(error%code == 0) stop 3
  if(any(storage /= -17)) stop 4
  ! A failed message allocation leaves what unallocated. Copy that state safely.
  if(allocated(error%what)) deallocate(error%what)
  error%code=11400
  copied=error
  if(copied%code /= 11400 .or. allocated(copied%what)) stop 5
  call p%cmd_val("setNestedExceptions", 1)
  call p%cmd_val("throw", "test_nested1", error=error)
  copied=error
  if(.not. allocated(copied%nested)) stop 6
  if(.not. allocated(copied%nested%nested)) stop 7
  if(copied%nested%nested%what /= error%nested%nested%what) stop 8
  call p%finalize()
end subroutine TESTEMPTY
