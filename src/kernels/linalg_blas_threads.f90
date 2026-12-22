! linalg_blas_threads.f90
! SPDX-License-Identifier: MIT
module linalg_blas_threads
    !! Control of the threads that BLAS itself uses within a thread team.
    !!
    !! This version does nothing. CMake replaces it with
    !! optional/linalg_blas_threads_mkl.f90 when the BLAS library is oneMKL.
    implicit none
    private
    public :: limit_blas_threads
    public :: restore_blas_threads
contains
! ------------------------------------------------------------------------------
function limit_blas_threads() result(previous)
    !! Make BLAS calls from the calling thread serial, where supported.
    integer :: previous
        !! Setting to pass to RESTORE_BLAS_THREADS.

    previous = 0
end function

! ------------------------------------------------------------------------------
subroutine restore_blas_threads(previous)
    !! Undo LIMIT_BLAS_THREADS for the calling thread.
    integer, intent(in) :: previous
        !! Setting returned by LIMIT_BLAS_THREADS, unused here.
end subroutine

! ------------------------------------------------------------------------------
end module
