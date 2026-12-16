! Copyright 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program test_sparse_direct
    !! Test reusable pivoted LU and symbolic/numeric sparse Cholesky.
    use iso_fortran_env, only : real64, int64
    use ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan
    use omp_lib, only : omp_set_num_threads, omp_get_max_threads
    use linalg_sparse, only : csr_matrix, dense_to_csr, sparse_direct_solver, &
        sparse_direct_solve, create_empty_csr_matrix
    use linalg_errors, only : LA_NO_ERROR, LA_NOT_INITIALIZED_ERROR, &
        LA_MATRIX_FORMAT_ERROR, LA_POSITIVE_DEFINITE_ERROR, &
        LA_SINGULAR_MATRIX_ERROR, LA_INVALID_INPUT_ERROR, &
        LA_MATRIX_DIMENSION_ERROR
    implicit none
    integer, parameter :: n = 12
    type(csr_matrix) :: a, altered
    type(sparse_direct_solver) :: solver
    real(real64) :: lower(n,n), dense(n,n), exact(n), rhs(n), x(n)
    real(real64) :: pivoted(4,4), px(4), pb(4), py(4)
    real(real64), allocatable, dimension(:) :: concurrent, one_shot, star_rhs, &
        star_x, star_exact, large_rhs, large_x
    real(real64), allocatable, dimension(:,:) :: star
    integer :: i, p, flag, choice, errors, large_n, left, right, tmp
    integer(int64) :: natural_nnz
    real(real64) :: tmp_value
    character(len=7) :: ordering

    call omp_set_num_threads(min(4,omp_get_max_threads()))
    lower = 0.0d0
    do i = 1, n
        lower(i,i) = 2.0d0+real(i,real64)*0.1d0
        if (i > 1) lower(i,i-1) = -0.5d0
        if (i > 3) lower(i,i-3) = 0.25d0
        exact(i) = 0.5d0+real(i,real64)/n
    end do
    dense = matmul(lower,transpose(lower))
    a = dense_to_csr(dense)
    ! Preserve the matrix while exercising unsorted CSR columns.
    do i = 1, n
        left = a%row_indices(i)
        right = a%row_indices(i+1)-1
        do while (left < right)
            tmp = a%column_indices(left)
            a%column_indices(left) = a%column_indices(right)
            a%column_indices(right) = tmp
            tmp_value = a%values(left)
            a%values(left) = a%values(right)
            a%values(right) = tmp_value
            left = left+1
            right = right-1
        end do
    end do
    rhs = matmul(dense,exact)

    do choice = 1, 2
        ordering = 'natural'
        if (choice == 2) ordering = 'rcm'
        call solver%analyze(a, flag, ordering=ordering, &
            matrix_type='positive_definite')
        if (flag /= LA_NO_ERROR .or. .not.solver%is_analyzed()) &
            error stop 'SPD analysis failed'
        call solver%solve(rhs, x, flag)
        if (flag /= LA_NOT_INITIALIZED_ERROR) &
            error stop 'Solve accepted missing numerical factors'
        call solver%factor(a, flag)
        if (flag /= LA_NO_ERROR .or. .not.solver%is_factored()) &
            error stop 'SPD factorization failed'
        if (solver%factor_nonzeros() < n) &
            error stop 'Invalid Cholesky factor storage'
        call solver%solve(rhs, x, flag)
        if (flag /= LA_NO_ERROR) error stop 'SPD solve failed'
        if (maxval(abs(x-exact)) > 1.0d-11) &
            error stop 'SPD solution is inaccurate'

        altered = a
        altered%values = 1.5d0*altered%values
        call solver%factor(altered, flag)
        if (flag /= LA_NO_ERROR) error stop 'SPD refactorization failed'
        call solver%solve(1.5d0*rhs, x, flag)
        if (flag /= LA_NO_ERROR) error stop 'SPD refactored solve failed'
        if (maxval(abs(x-exact)) > 1.0d-11) &
            error stop 'SPD refactored solution is inaccurate'

        errors = 0
        !$omp parallel default(shared) private(concurrent,flag) &
        !$omp reduction(+:errors) num_threads(4)
        allocate(concurrent(n))
        call solver%solve(1.5d0*rhs, concurrent, flag)
        if (flag /= LA_NO_ERROR) errors = errors+1
        if (maxval(abs(concurrent-exact)) > 1.0d-11) errors = errors+1
        deallocate(concurrent)
        !$omp end parallel
        if (errors /= 0) error stop 'Concurrent SPD solves failed'
    end do

    altered = a
    altered%column_indices(1) = n
    call solver%factor(altered, flag)
    if (flag == LA_NO_ERROR .or. solver%is_factored()) &
        error stop 'Changed pattern was accepted'
    if (.not.solver%is_analyzed()) error stop 'Analysis was lost'

    call solver%factor(a, flag)
    if (flag /= LA_NO_ERROR) error stop 'Recovery after mismatch failed'
    altered = a
    do p = altered%row_indices(1), altered%row_indices(2)-1
        if (altered%column_indices(p) == 2) &
            altered%values(p) = altered%values(p)*1.5d0
    end do
    call solver%factor(altered, flag)
    if (flag /= LA_MATRIX_FORMAT_ERROR .or. solver%is_factored()) &
        error stop 'Nonsymmetric refactorization was accepted'

    ! A star graph exposes fill from eliminating the central vertex first.
    allocate(star(64,64), star_exact(64), star_rhs(64), star_x(64))
    star = 0.0d0
    star(1,1) = 64.0d0
    do i = 2, 64
        star(i,i) = 2.0d0
        star(1,i) = -1.0d0
        star(i,1) = -1.0d0
    end do
    star_exact = 1.0d0
    star_rhs = matmul(star,star_exact)
    altered = dense_to_csr(star)
    call solver%analyze(altered, flag, matrix_type='positive_definite')
    if (flag /= LA_NO_ERROR) error stop 'Star analysis failed'
    call solver%factor(altered, flag)
    if (flag /= LA_NO_ERROR) error stop 'Star factorization failed'
    natural_nnz = solver%factor_nonzeros()
    call solver%analyze(altered, flag, ordering='rcm', &
        matrix_type='positive_definite')
    if (flag /= LA_NO_ERROR) error stop 'Ordered star analysis failed'
    call solver%factor(altered, flag)
    if (flag /= LA_NO_ERROR) error stop 'Ordered star factorization failed'
    if (solver%factor_nonzeros() >= natural_nnz) &
        error stop 'Ordering did not reduce star factor fill'
    call solver%solve(star_rhs, star_x, flag)
    if (flag /= LA_NO_ERROR) error stop 'Ordered star solve failed'
    if (maxval(abs(star_x-star_exact)) > 1.0d-11) &
        error stop 'Ordered star solution is inaccurate'

    ! Exercise work-size-gated permutation and residual kernels.
    large_n = 110000
    altered = create_empty_csr_matrix(large_n,large_n,large_n)
    do i = 1, large_n
        altered%row_indices(i) = i
        altered%column_indices(i) = i
        altered%values(i) = 2.0d0
    end do
    altered%row_indices(large_n+1) = large_n+1
    allocate(large_rhs(large_n), large_x(large_n))
    large_rhs = 2.0d0
    call solver%analyze(altered, flag, matrix_type='positive_definite')
    if (flag /= LA_NO_ERROR) error stop 'Large diagonal analysis failed'
    call solver%factor(altered, flag)
    if (flag /= LA_NO_ERROR) error stop 'Large diagonal factorization failed'
    call solver%solve(large_rhs, large_x, flag)
    if (flag /= LA_NO_ERROR) error stop 'Large diagonal solve failed'
    if (maxval(abs(large_x-1.0d0)) > 1.0d-12) &
        error stop 'Large diagonal solution is inaccurate'
    errors = 0
    !$omp parallel default(shared) private(concurrent,flag) &
    !$omp reduction(+:errors) num_threads(4)
    allocate(concurrent(large_n))
    call solver%solve(large_rhs, concurrent, flag)
    if (flag /= LA_NO_ERROR) errors = errors+1
    if (maxval(abs(concurrent-1.0d0)) > 1.0d-12) errors = errors+1
    deallocate(concurrent)
    !$omp end parallel
    if (errors /= 0) error stop 'Concurrent large solves failed'

    dense(1,2) = dense(1,2)+1.0d0
    altered = dense_to_csr(dense)
    call solver%analyze(altered, flag, matrix_type='positive_definite')
    if (flag /= LA_MATRIX_FORMAT_ERROR) &
        error stop 'Nonsymmetric SPD input was accepted'
    altered = dense_to_csr(reshape([1.0d0,2.0d0,2.0d0,1.0d0],[2,2]))
    call solver%analyze(altered, flag, matrix_type='positive_definite')
    if (flag /= LA_NO_ERROR) error stop 'Indefinite analysis failed'
    call solver%factor(altered, flag)
    if (flag /= LA_POSITIVE_DEFINITE_ERROR) &
        error stop 'Indefinite matrix was accepted'
    call solver%analyze(a, flag, matrix_type='positive_definite', &
        pivot_threshold=1.0d0)
    if (flag /= LA_INVALID_INPUT_ERROR) &
        error stop 'Cholesky accepted LU pivot control'

    pivoted = reshape([0.0d0,1.0d0,1.0d0,1.0d0, &
        1.0d0,4.0d0,0.0d0,0.0d0, 1.0d0,0.0d0,5.0d0,0.0d0, &
        1.0d0,0.0d0,0.0d0,6.0d0], [4,4])
    pivoted(2,1) = 2.0d0
    pivoted(3,4) = 0.25d0
    px = [1.0d0,2.0d0,3.0d0,4.0d0]
    pb = matmul(pivoted,px)
    altered = dense_to_csr(pivoted)
    do choice = 1, 2
        ordering = 'natural'
        if (choice == 2) ordering = 'rcm'
        call solver%analyze(altered, flag, ordering=ordering, &
            pivot_threshold=0.5d0, refinement_steps=2)
        if (flag /= LA_NO_ERROR) error stop 'LU analysis failed'
        call solver%factor(altered, flag)
        if (flag /= LA_NO_ERROR) error stop 'Pivoted LU failed'
        call solver%solve(pb, py, flag)
        if (flag /= LA_NO_ERROR) error stop 'Pivoted LU solve failed'
        if (maxval(abs(py-px)) > 1.0d-11) &
            error stop 'Pivoted LU solution is inaccurate'
    end do
    one_shot = sparse_direct_solve(altered, pb)
    if (maxval(abs(one_shot-px)) > 1.0d-11) &
        error stop 'One-shot direct solve failed'
    call solver%solve(pb(:3), py, flag)
    if (flag /= LA_MATRIX_DIMENSION_ERROR .or. .not.all(ieee_is_nan(py))) &
        error stop 'Invalid RHS dimension was accepted'
    pb(1) = ieee_value(0.0d0,ieee_quiet_nan)
    call solver%solve(pb, py, flag)
    if (flag /= LA_INVALID_INPUT_ERROR .or. .not.all(ieee_is_nan(py))) &
        error stop 'Nonfinite RHS was accepted'

    do p = 1, size(altered%values)
        altered%values(p) = 0.0d0
    end do
    call solver%factor(altered, flag)
    if (flag /= LA_SINGULAR_MATRIX_ERROR .or. solver%is_factored()) &
        error stop 'Singular LU matrix was accepted'
    call solver%analyze(a, flag, ordering='invalid')
    if (flag /= LA_INVALID_INPUT_ERROR .or. solver%is_analyzed()) &
        error stop 'Invalid ordering was accepted'
    print *, 'Sparse direct solver tests passed.'
end program
