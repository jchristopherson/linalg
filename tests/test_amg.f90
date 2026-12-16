! Copyright 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program test_amg
    !! Test coarse solves, invalid matrices, multilevel GMRES, and concurrency.
    use iso_fortran_env, only : real64
    use omp_lib, only : omp_get_max_threads, omp_set_num_threads
    use linalg_sparse, only : csr_matrix, create_empty_csr_matrix
    use linalg_iterative_solvers, only : csr_operator, gmres_solve, &
        iterative_solver_info
    use linalg_amg, only : amg_preconditioner, amg_setup
    use linalg_errors, only : LA_NO_ERROR, LA_POSITIVE_DEFINITE_ERROR, &
        LA_MATRIX_NOT_SQUARE_ERROR
    implicit none
    type(csr_matrix) :: a
    type(csr_operator) :: op
    type(amg_preconditioner) :: pre
    type(iterative_solver_info) :: info
    integer :: flag, i, j, k, row, p, grid, n, errors
    real(real64), allocatable, dimension(:) :: b, x, exact, result

    call omp_set_num_threads(min(4, omp_get_max_threads()))
    a = create_empty_csr_matrix(2, 2, 4)
    a%row_indices = [1,3,5]
    a%column_indices = [1,2,1,2]
    a%values = [2.0d0,-1.0d0,-1.0d0,2.0d0]
    call amg_setup(a, pre, flag)
    if (flag /= LA_NO_ERROR .or. pre%level_count() /= 1) &
        error stop 'AMG coarse setup failed'
    allocate(b(2), result(2))
    b = [1.0d0, 0.0d0]
    call pre%apply(b, result)
    if (maxval(abs(result-[2.0d0/3.0d0,1.0d0/3.0d0])) > 1.0d-12) &
        error stop 'AMG coarse solve is incorrect'
    a%values(1) = -2.0d0
    call amg_setup(a, pre, flag)
    if (flag /= LA_POSITIVE_DEFINITE_ERROR .or. pre%size(1) /= 0) &
        error stop 'AMG accepted a negative diagonal'
    a%values = [1.0d0,-1.0d0,-1.0d0,1.0d0]
    call amg_setup(a, pre, flag)
    if (flag /= LA_POSITIVE_DEFINITE_ERROR .or. pre%size(1) /= 0) &
        error stop 'AMG accepted a singular coarse matrix'
    a = create_empty_csr_matrix(2, 3, 2)
    a%row_indices = [1,2,3]
    a%column_indices = [1,2]
    a%values = 1.0d0
    call amg_setup(a, pre, flag)
    if (flag /= LA_MATRIX_NOT_SQUARE_ERROR) &
        error stop 'AMG accepted rectangular A'
    deallocate(b, result)

    n = 128
    a = create_empty_csr_matrix(n, n, n)
    do i = 1, n
        a%row_indices(i) = i
        a%column_indices(i) = i
        a%values(i) = real(i,real64)
    end do
    a%row_indices(n+1) = n+1
    call amg_setup(a, pre, flag)
    if (flag /= LA_NO_ERROR) error stop 'Diagonal AMG setup failed'
    allocate(b(n), result(n))
    b = 1.0d0
    call pre%apply(b, result)
    if (maxval(abs(result*a%values-b)) > 1.0d-12) &
        error stop 'Diagonal AMG solve is incorrect'
    deallocate(b, result)

    grid = 25
    n = grid**3
    a = create_empty_csr_matrix(n, n, 7*n-6*grid*grid)
    p = 1
    do k = 1, grid
        do j = 1, grid
            do i = 1, grid
                row = i + grid*(j-1) + grid*grid*(k-1)
                a%row_indices(row) = p
                call add(row, 6.0d0)
                if (i > 1) call add(row-1, -1.0d0)
                if (i < grid) call add(row+1, -1.0d0)
                if (j > 1) call add(row-grid, -1.0d0)
                if (j < grid) call add(row+grid, -1.0d0)
                if (k > 1) call add(row-grid*grid, -1.0d0)
                if (k < grid) call add(row+grid*grid, -1.0d0)
            end do
        end do
    end do
    a%row_indices(n+1) = p
    op = csr_operator(a)
    call amg_setup(a, pre, flag)
    if (flag /= LA_NO_ERROR .or. pre%level_count() < 2) &
        error stop 'AMG multilevel setup failed'
    allocate(exact(n), b(n), result(n))
    do i = 1, n
        exact(i) = 1.0d0 + sin(real(i,real64)*0.01d0)
    end do
    call op%apply(exact, b)
    call gmres_solve(op, b, x, preconditioner=pre, tol=1.0d-9, &
        maxits=100, flag=flag, info=info)
    if (flag /= LA_NO_ERROR .or. .not.info%converged) &
        error stop 'AMG-preconditioned GMRES failed'
    if (norm2(x-exact)/norm2(exact) > 1.0d-7) &
        error stop 'AMG solution is inaccurate'

    ! Reuse the fixed hierarchy when the matrix values change uniformly.
    a%values = 1.1d0*a%values
    op = csr_operator(a)
    call op%apply(exact, b)
    call gmres_solve(op, b, x, preconditioner=pre, tol=1.0d-9, &
        maxits=100, flag=flag, info=info)
    if (flag /= LA_NO_ERROR .or. norm2(x-exact)/norm2(exact) > 1.0d-7) &
        error stop 'AMG reuse after a coefficient change failed'

    ! A weak interface gives a variable-coefficient SPD diffusion matrix.
    do k = 1, grid
        do j = 1, grid
            do i = grid/2, grid/2+1
                row = i + grid*(j-1) + grid*grid*(k-1)
                do p = a%row_indices(row), a%row_indices(row+1)-1
                    if (a%column_indices(p) == row) &
                        a%values(p) = a%values(p)-1.0989d0
                    if (abs(a%column_indices(p)-row) == 1) then
                        if ((i == grid/2 .and. a%column_indices(p) > row) &
                            .or. (i == grid/2+1 .and. &
                            a%column_indices(p) < row)) &
                            a%values(p) = -0.0011d0
                    end if
                end do
            end do
        end do
    end do
    op = csr_operator(a)
    call op%apply(exact, b)
    call amg_setup(a, pre, flag)
    if (flag /= LA_NO_ERROR) error stop 'Variable-coefficient setup failed'
    call gmres_solve(op, b, x, preconditioner=pre, tol=1.0d-9, &
        maxits=100, flag=flag, info=info)
    if (flag /= LA_NO_ERROR .or. norm2(x-exact)/norm2(exact) > 1.0d-7) &
        error stop 'Variable-coefficient AMG solve failed'
    call pre%apply(b, result)
    errors = 0
    deallocate(x)
    !$omp parallel default(shared) private(x) reduction(+:errors) &
    !$omp num_threads(min(4,omp_get_max_threads()))
    allocate(x(n))
    call pre%apply(b, x)
    if (maxval(abs(x-result)) > 1.0d-12) errors = errors+1
    deallocate(x)
    !$omp end parallel
    if (errors /= 0) error stop 'Concurrent AMG applications differ'
    print *, 'AMG passed; levels, matvecs, maximum threads:', &
        pre%level_count(), info%matvecs, omp_get_max_threads()

contains
    ! --------------------------------------------------------------------------
    subroutine add(column, value)
        !! Append an entry to the current CSR row.
        integer, intent(in) :: column
            !! Column of the appended entry.
        real(real64), intent(in) :: value
            !! Coefficient of the appended entry.
        a%column_indices(p) = column
        a%values(p) = value
        p = p+1
    end subroutine
end program
