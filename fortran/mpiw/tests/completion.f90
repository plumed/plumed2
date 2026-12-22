program completion
  use, intrinsic :: iso_c_binding
  use mpi_f08
  implicit none
  interface
    function check_completion(comm, mode) bind(C) result(rc)
      import c_int
      integer(c_int), value :: comm, mode
      integer(c_int) :: rc
    end function

    function check_reduce_scatter(comm, input, counts, count, expected) bind(C) result(rc)
      import c_int
      integer(c_int), value :: comm, count
      integer(c_int), intent(in) :: input(6), counts(*), expected(*)
      integer(c_int) :: rc
    end function
  end interface

  integer :: ierr, mode, injected, rank, size, color, local_size, other_leader, i
  type(MPI_Comm) :: local_comm, intercomm
  integer(c_int) :: sendbuf(6), recvbuf(3)
  integer(c_int), allocatable :: recvcounts(:)

  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, size, ierr)
  call require(size == 5, 'use five MPI ranks')
  call MPI_Comm_set_errhandler(MPI_COMM_SELF, MPI_ERRORS_RETURN, ierr)
  call require(ierr == MPI_SUCCESS, 'set MPI_ERRORS_RETURN')

  call plumed_f_gcreate()
  call plumed_f_ginject_mpi_provider(injected)
  call require(injected == 1, 'inject Fortran provider')

  do mode = 1, 4
    call require(check_completion(MPI_COMM_SELF%MPI_VAL, int(mode, c_int)) == 0, 'public completion outputs')
  end do

  color = merge(0, 1, rank < 2)
  other_leader = merge(2, 0, color == 0)
  call MPI_Comm_split(MPI_COMM_WORLD, color, rank, local_comm, ierr)
  call require(ierr == MPI_SUCCESS, 'split MPI world')
  call MPI_Intercomm_create(local_comm, 0, MPI_COMM_WORLD, other_leader, 60, intercomm, ierr)
  call require(ierr == MPI_SUCCESS, 'create an intercommunicator')
  call MPI_Comm_size(local_comm, local_size, ierr)
  allocate(recvcounts(local_size))
  recvcounts = 6 / local_size
  sendbuf = [(10*rank + i, i=1,6)]
  call MPI_Reduce_scatter(sendbuf, recvbuf, recvcounts, MPI_INT, MPI_SUM, intercomm, ierr)
  call require(ierr == MPI_SUCCESS, 'native intercommunicator reduce_scatter')
  call require(check_reduce_scatter(intercomm%MPI_VAL, sendbuf, recvcounts, recvcounts(1), recvbuf) == 0, &
               'public intercommunicator reduce_scatter')
  call MPI_Comm_free(intercomm, ierr)
  call MPI_Comm_free(local_comm, ierr)
  call plumed_f_gfinalize()
  call MPI_Finalize(ierr)

contains

  subroutine require(condition, message)
    logical, intent(in) :: condition
    character(len=*), intent(in) :: message
    integer :: rc
    if (condition) return
    write(*,'(a,i0,2a)') 'Rank ', rank, ': ', message
    call MPI_Abort(MPI_COMM_WORLD, 1, rc)
  end subroutine

end program
