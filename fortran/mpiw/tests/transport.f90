program transport
  use, intrinsic :: iso_c_binding
  use mpi_f08, only: MPI_Comm, MPI_Datatype, MPI_Status
  use plumed_mpiw_abi, only: provider_descriptor, function_entry, metadata_entry, plumed_mpi_provider_ptr
  use plumed_mpiw_provider, only: plumed_f_mpi_implementation
  use test_system
  implicit none

  abstract interface
    subroutine convert(comm, native) bind(C)
      import c_ptr
      type(c_ptr), value :: comm, native
    end subroutine

    subroutine exchange(send, scount, stype, dest, stag, recv, rcount, rtype, source, rtag, comm, status, result) bind(C)
      import c_ptr
      type(c_ptr), value :: send, scount, stype, dest, stag, recv, rcount, rtype, source, rtag, comm, status, result
    end subroutine

    subroutine get_count(status, datatype, count, result) bind(C)
      import c_ptr
      type(c_ptr), value :: status, datatype, count, result
    end subroutine

    subroutine access_value(value) bind(C)
      import c_ptr
      type(c_ptr), value :: value
    end subroutine
  end interface

  type(provider_descriptor), pointer :: descriptor
  type(function_entry), pointer :: functions(:)
  type(metadata_entry), pointer :: values(:)
  type(MPI_Comm), target :: native_comm
  type(MPI_Datatype), target :: native_double
  procedure(convert), pointer :: comm_f2c
  procedure(exchange), pointer :: sendrecv
  procedure(get_count), pointer :: count_status
  procedure(access_value), pointer :: get_double
  integer(c_int), target :: rc, peer, tag = 42, send_count = 1, recv_count = 2, actual_count
  type(MPI_Status), target :: status
  real(c_double), target :: sent, received(2)
  character(len=100) :: reason
  type(plumed_mpi_provider_ptr) :: provider

  call start_mpi()
  provider = plumed_f_mpi_implementation(reason)
  call require(c_associated(provider%ptr), 'could not construct provider: '//trim(reason))
  call c_f_pointer(provider%ptr, descriptor)
  call c_f_pointer(descriptor%functions, functions, [int(descriptor%function_count)])
  call c_f_pointer(descriptor%metadata, values, [int(descriptor%metadata_count)])
  call c_f_procpointer(find_function('MPI_Comm_f2c'), comm_f2c)
  call c_f_procpointer(find_function('MPI_Sendrecv'), sendrecv)
  call c_f_procpointer(find_function('MPI_Get_count'), count_status)
  call c_f_procpointer(find_value('value:MPI_DOUBLE'), get_double)
  call comm_f2c(c_loc(comm), c_loc(native_comm))
  call get_double(c_loc(native_double))

  call require(descriptor%status_size == c_sizeof(status), 'wrong status size')
  peer = ranks - 1 - rank
  sent = rank + 0.25_c_double
  received = -1
  call sendrecv(c_loc(sent), c_loc(send_count), c_loc(native_double), c_loc(peer), c_loc(tag), &
                c_loc(received(1)), c_loc(recv_count), c_loc(native_double), c_loc(peer), c_loc(tag), &
                c_loc(native_comm), c_loc(status), c_loc(rc))
  call require(rc == 0, 'MPI_Sendrecv failed')
  call require(abs(received(1) - (peer + 0.25_c_double)) < 1.e-12_c_double, 'wrong message')
  call count_status(c_loc(status), c_loc(native_double), c_loc(actual_count), c_loc(rc))
  call require(rc == 0 .and. actual_count == 1, 'wrong status count')
  call finish_mpi()

contains

  logical function matches(address, name)
    type(c_ptr), intent(in) :: address
    character(len=*), intent(in) :: name
    character(kind=c_char), pointer :: bytes(:)
    integer :: i
    call c_f_pointer(address, bytes, [len(name) + 1])
    matches = .false.
    do i = 1, len(name)
      if (bytes(i) /= name(i:i)) return
    end do
    matches = bytes(len(name) + 1) == c_null_char
  end function

  function find_function(name) result(callback)
    character(len=*), intent(in) :: name
    type(c_funptr) :: callback
    integer :: i
    do i = 1, size(functions)
      if (.not. matches(functions(i)%name, name)) cycle
      callback = functions(i)%callback
      return
    end do
    callback = c_null_funptr
    call require(.false., 'missing function: '//name)
  end function

  function find_value(name) result(callback)
    character(len=*), intent(in) :: name
    type(c_funptr) :: callback
    type(c_funptr), pointer :: stored
    integer :: i
    do i = 1, size(values)
      if (.not. matches(values(i)%name, name)) cycle
      call c_f_pointer(values(i)%value, stored)
      callback = stored
      return
    end do
    callback = c_null_funptr
    call require(.false., 'missing value: '//name)
  end function
end program transport
