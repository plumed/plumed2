module test_system
  use, intrinsic :: iso_c_binding
  use mpi
  implicit none
  integer, parameter :: natoms = 2
  integer(c_int), target :: comm, local, indices(natoms)
  integer :: world_rank, group, rank, ranks
  real(c_double), target :: positions(3,natoms), forces(3,natoms), masses(natoms), charges(natoms)
  real(c_double), target :: box(3,3), virial(3,3), bias

contains

  subroutine start_mpi()
    integer :: ierr, world_size, i

    call MPI_Init(ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD, world_rank, ierr)
    call MPI_Comm_size(MPI_COMM_WORLD, world_size, ierr)
    group = mod(world_rank, 2)
    call MPI_Comm_split(MPI_COMM_WORLD, group, world_rank, comm, ierr)
    call MPI_Comm_rank(comm, rank, ierr)
    call MPI_Comm_size(comm, ranks, ierr)
    call require(world_size == 1 .or. world_size == 4, 'use one or four MPI ranks')
    call require(ranks == 1 .or. ranks == 2, 'unexpected communicator size')

    local = natoms / ranks
    positions = 0
    forces = 0
    masses = 1
    charges = 0
    box = 0
    virial = 0
    bias = -1
    do i = 1, 3
      box(i,i) = 10
    end do
    do i = 1, local
      indices(i) = rank*local + i - 1
      positions(1,i) = (2 + group)*indices(i)
    end do
  end subroutine

  subroutine require(condition, reason)
    logical, intent(in) :: condition
    character(len=*), intent(in) :: reason
    integer :: ierr

    if (condition) return
    write(*,'(a,i0,2a)') 'Rank ', world_rank, ': ', reason
    call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
  end subroutine

  subroutine check_result()
    integer :: i
    real(c_double) :: expected

    expected = 0.5_c_double*(1 + group)**2
    call require(abs(bias - expected) < 1.e-12_c_double, 'incorrect bias')
    do i = 1, local
      expected = (1 + group)*(1 - 2*indices(i))
      call require(abs(forces(1,i) - expected) < 1.e-12_c_double, 'incorrect force')
    end do
  end subroutine

  subroutine finish_mpi()
    integer :: ierr

    call MPI_Comm_free(comm, ierr)
    call MPI_Finalize(ierr)
  end subroutine
end module test_system
