program main
  use iso_c_binding
  use plumed_module
  implicit none
  interface
    function captured_empty_buffer() bind(C) result(empty)
      import
      integer(c_int) :: empty
    end function captured_empty_buffer
  end interface
  character(32) :: p
  integer(c_int) :: storage(2,2)
  call plumed_f_create(p)
  call plumed_f_cmd(p,"getApiVersion"//c_null_char,storage(:0,:))
  if(captured_empty_buffer()/=1) stop 1
  call plumed_f_cmd(p,"getApiVersion"//c_null_char,storage(:,:0))
  if(captured_empty_buffer()/=1) stop 2
  call plumed_f_cmd(p,"getApiVersion"//c_null_char,storage)
  if(captured_empty_buffer()/=0) stop 3
  call plumed_f_cmd(p,"getApiVersion"//c_null_char,"")
  if(captured_empty_buffer()/=1) stop 4
  call plumed_f_finalize(p)
  call plumed_f_gcreate()
  call plumed_f_gcmd("getApiVersion"//c_null_char,storage(:,:0))
  if(captured_empty_buffer()/=1) stop 5
  call plumed_f_gfinalize()
  open(10,file="output")
  write(10,'(a)') "OK"
  close(10)
end program main
