! Copyright 2026 Jason Christopherson
! SPDX-License-Identifier: MIT

program test_blas_threads
    !! Check that a parallel sparse Cholesky factorization keeps oneMKL serial
    !! within its team and restores the caller's oneMKL setting.
    use iso_c_binding, only : c_int
    use omp_lib, only : omp_get_max_threads, omp_set_num_threads
    use linalg_blas_threads, only : limit_blas_threads, restore_blas_threads
    use linalg_errors, only : LA_NO_ERROR
    use linalg_sparse, only : csr_matrix, sparse_direct_solver, &
        sparse_direct_diagnostics, create_empty_csr_matrix
    implicit none
    interface
        function set_local(threads) result(previous) &
            bind(C, name="MKL_Set_Num_Threads_Local")
            !! Set the thread count of oneMKL for the calling thread.
            import :: c_int
            integer(c_int), intent(in), value :: threads
                !! New count, or zero to use the global setting.
            integer(c_int) :: previous
                !! Previous count, or zero if the global setting was in use.
        end function
        function get_max() result(threads) bind(C, name="MKL_Get_Max_Threads")
            !! Return the thread count that oneMKL would use.
            import :: c_int
            integer(c_int) :: threads
                !! Thread count for the calling thread.
        end function
    end interface
    type(csr_matrix) :: a
    type(sparse_direct_solver) :: solver
    type(sparse_direct_diagnostics) :: diagnostics
    integer :: flag, errors, previous
    integer(c_int) :: ignored

    errors = 0
    !$omp parallel num_threads(2) default(shared) private(previous,ignored) &
    !$omp reduction(+:errors)
    ignored = set_local(2_c_int)
    previous = limit_blas_threads()
    if (get_max() /= 1_c_int) errors = errors+1
    call restore_blas_threads(previous)
    if (set_local(0_c_int) /= 2_c_int) errors = errors+1
    !$omp end parallel
    if (errors /= 0) error stop 'oneMKL threads were not limited and restored'

    call omp_set_num_threads(max(2,min(4,omp_get_max_threads())))
    call make_grid(18,a)
    call solver%analyze(a,flag,ordering='mlnd', &
        matrix_type='positive_definite')
    if (flag /= LA_NO_ERROR) error stop 'Analysis failed'
    ignored = set_local(3_c_int)
    call solver%factor(a,flag)
    if (flag /= LA_NO_ERROR) error stop 'Factorization failed'
    diagnostics = solver%get_diagnostics()
    if (.not. diagnostics%parallel_factor) &
        error stop 'Factorization was not parallel'
    if (set_local(0_c_int) /= 3_c_int) &
        error stop 'Factorization changed the oneMKL setting'
contains
    subroutine make_grid(m, r)
        !! Build the seven-point Laplacian of an M-by-M-by-M grid.
        integer, intent(in) :: m
            !! Points along each edge.
        type(csr_matrix), intent(out) :: r
            !! Symmetric positive definite matrix.
        integer :: row, q, axis, step, coordinate

        r = create_empty_csr_matrix(m**3,m**3,7*m**3-6*m*m)
        q = 1
        do row = 1, m**3
            r%row_indices(row) = q
            do axis = -3, 3
                step = 0
                if (axis /= 0) then
                    step = m**(abs(axis)-1)
                    coordinate = mod((row-1)/step,m)
                    if (axis < 0 .and. coordinate == 0) cycle
                    if (axis > 0 .and. coordinate == m-1) cycle
                end if
                r%column_indices(q) = row+sign(step,axis)
                r%values(q) = merge(6.5d0,-1.0d0,axis == 0)
                q = q+1
            end do
        end do
        r%row_indices(m**3+1) = q
    end subroutine
end program
