! linalg_blas_threads_mkl.f90
! SPDX-License-Identifier: MIT
module linalg_blas_threads
    !! Control of the threads that oneMKL uses within a thread team.
    !!
    !! oneMKL runs serially inside a parallel region of its own OpenMP runtime.
    !! It cannot see regions of another runtime, such as GNU OpenMP with
    !! oneMKL's Intel threading layer. Every thread of the team then gets its
    !! own oneMKL thread pool, and pools of threads that later end are never
    !! released. Limiting each thread of the team avoids these pools.
    use iso_c_binding, only : c_int
    implicit none
    private
    public :: limit_blas_threads
    public :: restore_blas_threads

    interface
        function mkl_set_num_threads_local(threads) result(previous) &
            bind(C, name="MKL_Set_Num_Threads_Local")
            !! Set the thread count of oneMKL for the calling thread.
            import :: c_int
            integer(c_int), intent(in), value :: threads
                !! New count, or zero to use the global setting.
            integer(c_int) :: previous
                !! Previous count, or zero if the global setting was in use.
        end function
    end interface
contains
! ------------------------------------------------------------------------------
function limit_blas_threads() result(previous)
    !! Make oneMKL calls from the calling thread serial.
    integer :: previous
        !! Setting to pass to RESTORE_BLAS_THREADS.

    previous = int(mkl_set_num_threads_local(1_c_int))
end function

! ------------------------------------------------------------------------------
subroutine restore_blas_threads(previous)
    !! Undo LIMIT_BLAS_THREADS for the calling thread.
    integer, intent(in) :: previous
        !! Setting returned by LIMIT_BLAS_THREADS.
    integer(c_int) :: limited

    limited = mkl_set_num_threads_local(int(previous,c_int))
end subroutine

! ------------------------------------------------------------------------------
end module
