PROGRAM main
  USE PLUMED_F08_MODULE
  IMPLICIT NONE
  TYPE(PLUMED) :: p
  if(.not. plumed_installed()) then
    stop "plumed not installed"
  endif
  CALL TEST3()
  CALL TEST4()
  CALL TEST5()
  CALL TEST6()
  call p%cmd("init")
  call p%finalize()
  call TESTFULL()
  call TESTEMPTY()
  call TESTCREATEERROR()
CONTAINS
  subroutine TESTCREATEERROR()
    use iso_c_binding, only: c_int, c_char, c_null_char
    type(plumed) :: handle
    type(plumed_error) :: err
    interface
      function setenv(name,value,overwrite) bind(C)
        import c_int, c_char
        character(kind=c_char), intent(in) :: name(*), value(*)
        integer(c_int), value :: overwrite
        integer(c_int) :: setenv
      end function setenv
    end interface

    call plumed_create(handle, kernel="this-kernel-does-not-exist", error=err)
    if(err%code /= 1) error stop "missing kernel should return a generic error"
    call plumed_create(handle, error=err)
    if(err%code /= 0 .or. allocated(err%what)) error stop "successful create should clear the error"
    if(.not. handle%valid(error=err)) error stop "created handle should be valid"
    if(err%code /= 0) error stop "valid handle should not report an error"
    call handle%finalize()

    if(setenv("PLUMED_AUTOLOAD"//c_null_char,"invalid"//c_null_char,1_c_int) /= 0) then
      error stop "could not set PLUMED_AUTOLOAD"
    endif
    call plumed_create(handle, error=err)
    call check_autoload_error(err)
    if(handle%valid(error=err)) error stop "failed construction should give an invalid handle"
    call check_autoload_error(err)
    call handle%cmd("getApiVersion", error=err)
    call check_autoload_error(err)
    call handle%finalize()

    if(handle%valid(error=err)) error stop "failed lazy construction should give an invalid handle"
    call check_autoload_error(err)
  end subroutine TESTCREATEERROR

  subroutine check_autoload_error(err)
    type(plumed_error), intent(in) :: err
    if(err%code /= 10200 .or. .not. allocated(err%what)) error stop "missing constructor error"
    if(index(err%what,"Invalid PLUMED_AUTOLOAD") == 0) error stop "unexpected constructor error"
  end subroutine check_autoload_error
END PROGRAM main
