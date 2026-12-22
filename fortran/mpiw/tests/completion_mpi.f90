! Use real MPI operations with controlled error outputs for the completion tests.
! Some MPI Fortran bindings suppress those outputs when a receive really truncates.
module completion_mpi
  use mpi_f08, native_waitall => MPI_Waitall, native_testall => MPI_Testall, &
      native_waitsome => MPI_Waitsome, native_testsome => MPI_Testsome, &
      native_reduce_scatter => MPI_Reduce_scatter
  implicit none
  private :: report_status_error

contains

  subroutine report_status_error(count, statuses, ierr)
    integer, intent(in) :: count
    type(MPI_Status), intent(inout) :: statuses(*)
    integer, intent(inout) :: ierr

    statuses(:count)%MPI_ERROR = MPI_SUCCESS
    statuses(1)%MPI_ERROR = MPI_ERR_TRUNCATE
    ierr = MPI_ERR_IN_STATUS
  end subroutine

  subroutine MPI_Waitall(count, requests, statuses, ierr)
    integer, intent(in) :: count
    type(MPI_Request), intent(inout) :: requests(*)
    type(MPI_Status), intent(out) :: statuses(*)
    integer, intent(out) :: ierr

    call native_waitall(count, requests, statuses, ierr)
    if (ierr == MPI_SUCCESS .and. count > 0) call report_status_error(count, statuses, ierr)
  end subroutine

  subroutine MPI_Testall(count, requests, flag, statuses, ierr)
    integer, intent(in) :: count
    type(MPI_Request), intent(inout) :: requests(*)
    logical, intent(out) :: flag
    type(MPI_Status), intent(out) :: statuses(*)
    integer, intent(out) :: ierr

    call native_testall(count, requests, flag, statuses, ierr)
    if (ierr == MPI_SUCCESS .and. flag .and. count > 0) call report_status_error(count, statuses, ierr)
  end subroutine

  subroutine MPI_Waitsome(count, requests, outcount, indices, statuses, ierr)
    integer, intent(in) :: count
    type(MPI_Request), intent(inout) :: requests(*)
    integer, intent(out) :: outcount, indices(*), ierr
    type(MPI_Status), intent(out) :: statuses(*)

    call native_waitsome(count, requests, outcount, indices, statuses, ierr)
    if (ierr == MPI_SUCCESS .and. outcount > 0) call report_status_error(outcount, statuses, ierr)
  end subroutine

  subroutine MPI_Testsome(count, requests, outcount, indices, statuses, ierr)
    integer, intent(in) :: count
    type(MPI_Request), intent(inout) :: requests(*)
    integer, intent(out) :: outcount, indices(*), ierr
    type(MPI_Status), intent(out) :: statuses(*)

    call native_testsome(count, requests, outcount, indices, statuses, ierr)
    if (ierr == MPI_SUCCESS .and. outcount > 0) call report_status_error(outcount, statuses, ierr)
  end subroutine

  subroutine MPI_Reduce_scatter(sendbuf, recvbuf, recvcounts, datatype, op, comm, ierr)
    type(*), dimension(..), intent(in) :: sendbuf
    type(*), dimension(..) :: recvbuf
    integer, intent(in) :: recvcounts(:)
    type(MPI_Datatype), intent(in) :: datatype
    type(MPI_Op), intent(in) :: op
    type(MPI_Comm), intent(in) :: comm
    integer, intent(out) :: ierr
    integer :: local_size

    call MPI_Comm_size(comm, local_size, ierr)
    if (ierr /= MPI_SUCCESS) return
    if (size(recvcounts) /= local_size) then
      ierr = MPI_ERR_COUNT
      return
    end if
    call native_reduce_scatter(sendbuf, recvbuf, recvcounts, datatype, op, comm, ierr)
  end subroutine
end module
