program main
  use iso_c_binding
  use plumed_module
  implicit none
  interface
    function captured_empty_buffer() bind(C) result(empty)
      import
      integer(c_int) :: empty
    end function captured_empty_buffer
    function captured_correct_values() bind(C) result(correct)
      import
      integer(c_int) :: correct
    end function captured_correct_values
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
  storage=reshape([1_c_int,2_c_int,3_c_int,4_c_int],[2,2])
  call plumed_f_cmd(p,"values"//c_null_char,storage(1:2:2,:))
  if(captured_correct_values()/=1) stop 6
  ! Packed strided input need only remain readable during the call. Output
  ! copy-back from the helper function's temporary is compiler-dependent.
  call plumed_f_cmd(p,"output"//c_null_char,storage)
  if(storage(1,1)/=11.or.storage(1,2)/=13) stop 7
  if(storage(2,1)/=2.or.storage(2,2)/=4) stop 8
  call plumed_f_finalize(p)
  call plumed_f_gcreate()
  call plumed_f_gcmd("getApiVersion"//c_null_char,storage(:,:0))
  if(captured_empty_buffer()/=1) stop 5
  call plumed_f_gfinalize()
  open(10,file="output")
  write(10,'(a)') "OK"
  close(10)
end program main
