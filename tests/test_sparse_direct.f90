! Copyright 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program test_sparse_direct
    !! Test reusable pivoted LU and symbolic/numeric sparse Cholesky.
    use iso_fortran_env, only : real64, int64
    use ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan
    use omp_lib, only : omp_set_num_threads, omp_get_max_threads, &
        omp_get_thread_limit
    use linalg_sparse, only : csr_matrix, dense_to_csr, sparse_direct_solver, &
        sparse_direct_diagnostics, sparse_direct_solve, &
        create_empty_csr_matrix, matmul
    use linalg_errors, only : LA_NO_ERROR, LA_NOT_INITIALIZED_ERROR, &
        LA_MATRIX_FORMAT_ERROR, LA_POSITIVE_DEFINITE_ERROR, &
        LA_SINGULAR_MATRIX_ERROR, LA_INVALID_INPUT_ERROR, &
        LA_MATRIX_DIMENSION_ERROR
    implicit none
    integer, parameter :: n = 12
    type(csr_matrix) :: a, altered
    type(sparse_direct_solver) :: solver
    type(sparse_direct_solver) :: nested_solver
    type(sparse_direct_diagnostics) :: diagnostics
    real(real64) :: lower(n,n), dense(n,n), exact(n), rhs(n), x(n)
    real(real64) :: pivoted(4,4), px(4), pb(4), py(4)
    real(real64), allocatable, dimension(:) :: concurrent, one_shot, star_rhs, &
        star_x, star_exact, large_rhs, large_x
    real(real64), allocatable, dimension(:,:) :: star
    integer :: i, p, flag, choice, errors, large_n, left, right, tmp, j, block
    integer :: max_threads, bad_row
    integer :: custom_order(n)
    integer, parameter :: block_size = 50, block_count = 128
    integer(int64) :: natural_nnz
    real(real64) :: tmp_value, saved_diagonal, wi, wj
    character(len=7) :: ordering

    max_threads = min(4,omp_get_max_threads(),omp_get_thread_limit())
    call omp_set_num_threads(max_threads)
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
        diagnostics = solver%get_diagnostics()
        if (.not.diagnostics%fill_available .or. &
            .not.diagnostics%storage_estimate_available .or. &
            diagnostics%factor_entries /= solver%factor_nonzeros()) &
            error stop 'Symbolic Cholesky count mismatch'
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

    custom_order = [(n+1-i, i=1,n)]
    call solver%analyze(a, flag, permutation=custom_order, &
        matrix_type='positive_definite')
    if (flag /= LA_NO_ERROR) error stop 'Custom ordering analysis failed'
    call solver%factor(a, flag)
    if (flag /= LA_NO_ERROR) error stop 'Custom ordering factorization failed'
    call solver%solve(rhs, x, flag)
    if (flag /= LA_NO_ERROR .or. maxval(abs(x-exact)) > 1.0d-11) &
        error stop 'Custom ordering solution is inaccurate'
    custom_order(1) = custom_order(2)
    call solver%analyze(a, flag, permutation=custom_order, &
        matrix_type='positive_definite')
    if (flag /= LA_INVALID_INPUT_ERROR) &
        error stop 'Duplicate custom permutation accepted'
    custom_order = [(n+1-i, i=1,n)]
    custom_order(1) = n+1
    call solver%analyze(a, flag, permutation=custom_order, &
        matrix_type='positive_definite')
    if (flag /= LA_INVALID_INPUT_ERROR) &
        error stop 'Out-of-range custom permutation accepted'
    call solver%analyze(a, flag, permutation=custom_order(:n-1), &
        matrix_type='positive_definite')
    if (flag /= LA_INVALID_INPUT_ERROR) &
        error stop 'Wrong-size custom permutation accepted'
    custom_order(1) = n
    call solver%analyze(a, flag, ordering='nd', permutation=custom_order, &
        matrix_type='positive_definite')
    if (flag /= LA_INVALID_INPUT_ERROR) &
        error stop 'Conflicting ordering options accepted'
    diagnostics = solver%get_diagnostics()
    if (diagnostics%fill_available) &
        error stop 'Failed analysis retained stale fill diagnostics'
    call solver%analyze(a, flag, ordering='nd', &
        matrix_type='positive_definite')
    if (flag /= LA_NO_ERROR) error stop 'Analysis recovery failed'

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

    ! Independent dense SPD blocks create wide, nontrivial dependency levels.
    large_n = block_size*block_count
    altered = create_empty_csr_matrix(large_n,large_n,large_n*block_size)
    deallocate(large_rhs, large_x)
    allocate(large_rhs(large_n), large_x(large_n))
    p = 1
    do i = 1, large_n
        altered%row_indices(i) = p
        block = (i-1)/block_size
        wi = real(mod(17*i,29)+1,real64)/30.0d0
        large_rhs(i) = 0.0d0
        do j = 1, block_size
            altered%column_indices(p) = block*block_size+j
            wj = real(mod(17*altered%column_indices(p),29)+1,real64)/30.0d0
            altered%values(p) = wi*wj
            if (altered%column_indices(p) == i) &
                altered%values(p) = altered%values(p)+2.0d0
            large_rhs(i) = large_rhs(i)+altered%values(p)
            p = p+1
        end do
        if (mod(i,2) == 0) then
            left = altered%row_indices(i)
            right = p-1
            do while (left < right)
                tmp = altered%column_indices(left)
                altered%column_indices(left) = altered%column_indices(right)
                altered%column_indices(right) = tmp
                tmp_value = altered%values(left)
                altered%values(left) = altered%values(right)
                altered%values(right) = tmp_value
                left = left+1
                right = right-1
            end do
        end if
    end do
    altered%row_indices(large_n+1) = p
    call solver%analyze(altered, flag, ordering='nd', &
        matrix_type='positive_definite')
    if (flag /= LA_NO_ERROR) error stop 'Block analysis failed'
    call omp_set_num_threads(1)
    call solver%factor(altered, flag)
    if (flag /= LA_NO_ERROR) error stop 'Serial block factorization failed'
    call solver%solve(large_rhs, large_x, flag)
    if (flag /= LA_NO_ERROR .or. maxval(abs(large_x-1.0d0)) > 1.0d-11) &
        error stop 'Serial block solution is inaccurate'
    call omp_set_num_threads(max_threads)
    call solver%factor(altered, flag)
    if (flag /= LA_NO_ERROR) error stop 'Parallel block factorization failed'
    call solver%solve(large_rhs, large_x, flag)
    if (flag /= LA_NO_ERROR .or. maxval(abs(large_x-1.0d0)) > 1.0d-11) &
        error stop 'Parallel block solution is inaccurate'
    call solver%factor(altered, flag, compact_workspace=.true.)
    if (flag /= LA_NO_ERROR) error stop 'Compact block factorization failed'
    diagnostics = solver%get_diagnostics()
    if (max_threads > 1 .and. .not.diagnostics%parallel_factor) &
        error stop 'Compact block test did not use parallel factorization'
    call solver%solve(large_rhs, large_x, flag)
    if (flag /= LA_NO_ERROR .or. maxval(abs(large_x-1.0d0)) > 1.0d-11) &
        error stop 'Compact block solution is inaccurate'
    do choice = 1, 2
        bad_row = block_size/2
        if (choice == 2) bad_row = 3*block_size/4
        do p = altered%row_indices(bad_row), altered%row_indices(bad_row+1)-1
            if (altered%column_indices(p) == bad_row) exit
        end do
        saved_diagonal = altered%values(p)
        altered%values(p) = 0.0d0
        call solver%factor(altered, flag, compact_workspace=choice == 2)
        if (flag /= LA_POSITIVE_DEFINITE_ERROR .or. solver%is_factored()) &
            error stop 'Parallel factorization accepted an indefinite block'
        altered%values(p) = saved_diagonal
        call solver%factor(altered, flag)
        if (flag /= LA_NO_ERROR) error stop 'Parallel block recovery failed'
    end do
    errors = 0
    !$omp parallel default(shared) private(nested_solver,flag,concurrent) &
    !$omp reduction(+:errors) num_threads(2)
    allocate(concurrent(large_n))
    call nested_solver%analyze(altered, flag, ordering='nd', &
        matrix_type='positive_definite')
    if (flag == LA_NO_ERROR) call nested_solver%factor(altered, flag)
    if (flag == LA_NO_ERROR) call nested_solver%solve(large_rhs, concurrent, &
        flag)
    if (flag /= LA_NO_ERROR) then
        errors = errors+1
    else if (maxval(abs(concurrent-1.0d0)) > 1.0d-11) then
        errors = errors+1
    end if
    deallocate(concurrent)
    !$omp end parallel
    if (errors /= 0) error stop 'Nested block factorization failed'

    ! A connected grid exercises recursive separators rather than components.
    large_n = 18*18
    altered = create_empty_csr_matrix(large_n,large_n,5*large_n-4*18)
    deallocate(large_rhs, large_x)
    allocate(large_rhs(large_n), large_x(large_n))
    p = 1
    do i = 1, large_n
        altered%row_indices(i) = p
        if (i > 18) call grid_entry(i-18, -1.0d0)
        if (mod(i-1,18) > 0) call grid_entry(i-1, -1.0d0)
        call grid_entry(i, 5.0d0)
        if (mod(i,18) > 0) call grid_entry(i+1, -1.0d0)
        if (i <= large_n-18) call grid_entry(i+18, -1.0d0)
        large_rhs(i) = 5.0d0-real(p-altered%row_indices(i)-1,real64)
    end do
    altered%row_indices(large_n+1) = p
    do choice = 1, 2
        if (choice == 1) then
            call solver%analyze(altered, flag, ordering='nd', &
                matrix_type='positive_definite')
        else
            call solver%analyze(altered, flag, ordering='nd')
        end if
        if (flag /= LA_NO_ERROR) error stop 'Grid ND analysis failed'
        call solver%factor(altered, flag)
        if (flag /= LA_NO_ERROR) error stop 'Grid ND factorization failed'
        call solver%solve(large_rhs, large_x, flag)
        if (flag /= LA_NO_ERROR .or. maxval(abs(large_x-1.0d0)) > 1.0d-11) &
            error stop 'Grid ND solution is inaccurate'
    end do

    call test_grid_3d()
    call test_symmetry_tolerance()
    call test_multilevel_ordering()
    call test_multilevel_shapes()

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
contains
    subroutine test_grid_3d()
        !! Factor a 3D grid whose natural-order separators span several panels.
        integer, parameter :: m = 14, order = m**3
        type(csr_matrix) :: grid
        type(sparse_direct_solver) :: grid_solver
        character(len=7), parameter :: orderings(2) = ['natural', 'nd     ']
        real(real64) :: b(order), y(order), saved
        integer :: k, q, step, axis, coordinate, threads, last, status
        grid = create_empty_csr_matrix(order,order,7*order-6*m*m)
        q = 1
        do k = 1, order
            grid%row_indices(k) = q
            do axis = -3, 3
                step = 0
                if (axis /= 0) then
                    step = m**(abs(axis)-1)
                    coordinate = mod((k-1)/step,m)
                    if (axis < 0 .and. coordinate == 0) cycle
                    if (axis > 0 .and. coordinate == m-1) cycle
                end if
                grid%column_indices(q) = k+sign(step,axis)
                grid%values(q) = -1.0d0
                if (axis == 0) then
                    grid%values(q) = 6.5d0
                    last = q
                end if
                q = q+1
            end do
            b(k) = sum(grid%values(grid%row_indices(k):q-1))
        end do
        grid%row_indices(order+1) = q
        do k = 1, 2
            call grid_solver%analyze(grid, status, &
                ordering=trim(orderings(k)), refinement_steps=0, &
                matrix_type='positive_definite')
            if (status /= LA_NO_ERROR) error stop '3D grid analysis failed'
            do threads = 1, max_threads
                call omp_set_num_threads(threads)
                call grid_solver%factor(grid, status)
                if (status /= LA_NO_ERROR) error stop '3D grid factor failed'
                call grid_solver%solve(b, y, status)
                if (status /= LA_NO_ERROR .or. &
                    maxval(abs(y-1.0d0)) > 1.0d-11) &
                    error stop '3D grid solution is inaccurate'
            end do
            saved = grid%values(last)
            grid%values(last) = -1.0d0
            call grid_solver%factor(grid, status)
            if (status /= LA_POSITIVE_DEFINITE_ERROR .or. &
                grid_solver%is_factored()) &
                error stop 'Indefinite 3D grid was accepted'
            grid%values(last) = saved
        end do
    end subroutine

    subroutine test_multilevel_ordering()
        !! Check the multilevel nested-dissection ordering.
        integer, parameter :: m = 40, order = 2*m*m
        type(csr_matrix) :: grid, coupled
        type(sparse_direct_solver) :: multilevel
        real(real64) :: b(order), y(order), exact(order)
        integer :: nodes(order), i, j, k, di, dj, other, q, row, column, &
            status, breadth_first, fill, region_fill(2)

        ! Bilinear elements with two unknowns per node. As in isotropic
        ! elasticity, the unknowns of nodes on the same grid line are not
        ! coupled to each other, so the rows of one node differ.
        grid = create_empty_csr_matrix(order,order,14*order)
        q = 1
        do i = 1, m
            do j = 1, m
                do k = 1, 2
                    row = 2*(m*(i-1)+j-1)+k
                    nodes(row) = huge(1)-7*(m*(i-1)+j)
                    grid%row_indices(row) = q
                    do di = max(-1,1-i), min(1,m-i)
                        do dj = max(-1,1-j), min(1,m-j)
                            do other = 1, 2
                                column = row-k+other+2*(m*di+dj)
                                if (column == row) then
                                    call append(grid, q, column, 12.0d0)
                                else if (other == k) then
                                    call append(grid, q, column, -1.0d0)
                                else if (di*dj /= 0) then
                                    call append(grid, q, column, 0.5d0)
                                end if
                            end do
                        end do
                    end do
                end do
            end do
        end do
        grid%row_indices(order+1) = q
        grid%column_indices = grid%column_indices(:q-1)
        grid%values = grid%values(:q-1)
        exact = [(sin(real(i,real64)), i=1,order)]
        b = matmul(grid,exact)

        call multilevel%analyze(grid, status, ordering='nd', &
            matrix_type='positive_definite')
        call multilevel%factor(grid, status)
        breadth_first = multilevel%factor_nonzeros()
        do k = 1, 2
            if (k == 1) then
                call multilevel%analyze(grid, status, ordering='mlnd', &
                    matrix_type='positive_definite')
            else
                call multilevel%analyze(grid, status, ordering='mlnd', &
                    matrix_type='positive_definite', nodes=nodes)
            end if
            if (status /= LA_NO_ERROR) error stop 'Multilevel analysis failed'
            call multilevel%factor(grid, status)
            if (status /= LA_NO_ERROR) error stop 'Multilevel factor failed'
            call multilevel%solve(b, y, status)
            if (status /= LA_NO_ERROR .or. maxval(abs(y-exact)) > 1.0d-11) &
                error stop 'Multilevel solution is inaccurate'
            fill = multilevel%factor_nonzeros()
            if (fill >= breadth_first) &
                error stop 'Multilevel ordering did not reduce fill'
        end do

        ! The result must not depend on threads or an enclosing region.
        call omp_set_num_threads(1)
        call multilevel%analyze(grid, status, ordering='mlnd', &
            matrix_type='positive_definite', nodes=nodes)
        call multilevel%factor(grid, status)
        if (multilevel%factor_nonzeros() /= fill) &
            error stop 'Multilevel ordering depends on the thread count'
        call omp_set_num_threads(max_threads)
        !$omp parallel do private(multilevel, status) num_threads(2)
        do k = 1, 2
            call multilevel%analyze(grid, status, ordering='mlnd', &
                matrix_type='positive_definite', nodes=nodes)
            call multilevel%factor(grid, status)
            region_fill(k) = multilevel%factor_nonzeros()
        end do
        !$omp end parallel do
        if (any(region_fill /= fill)) &
            error stop 'Multilevel ordering differs in a parallel region'

        ! LU of an unsymmetric pattern.
        coupled = drop_forward_coupling(grid)
        b = matmul(coupled,exact)
        call multilevel%analyze(coupled, status, ordering='mlnd')
        if (status /= LA_NO_ERROR) error stop 'Unsymmetric analysis failed'
        call multilevel%factor(coupled, status)
        if (status /= LA_NO_ERROR) error stop 'Unsymmetric factor failed'
        call multilevel%solve(b, y, status)
        if (status /= LA_NO_ERROR .or. maxval(abs(y-exact)) > 1.0d-11) &
            error stop 'Unsymmetric solution is inaccurate'

        call multilevel%analyze(grid, status, ordering='nd', nodes=nodes)
        if (status /= LA_INVALID_INPUT_ERROR) &
            error stop 'Nodes were accepted with another ordering'
        call multilevel%analyze(grid, status, ordering='mlnd', &
            nodes=nodes(2:))
        if (status /= LA_INVALID_INPUT_ERROR) &
            error stop 'Too few nodes were accepted'
        nodes(3) = 0
        call multilevel%analyze(grid, status, ordering='mlnd', nodes=nodes)
        if (status /= LA_INVALID_INPUT_ERROR) &
            error stop 'A nonpositive node was accepted'
    end subroutine

    subroutine append(m, position, column, value)
        !! Store one coefficient and advance the position.
        type(csr_matrix), intent(inout) :: m
            !! Matrix with enough storage.
        integer, intent(inout) :: position
            !! Position to fill; the next one on output.
        integer, intent(in) :: column
            !! Column index.
        real(real64), intent(in) :: value
            !! Coefficient value.
        m%column_indices(position) = column
        m%values(position) = value
        position = position+1
    end subroutine

    function drop_forward_coupling(source) result(rst)
        !! Copy a matrix without its second superdiagonal.
        type(csr_matrix), intent(in) :: source
            !! Matrix to copy.
        type(csr_matrix) :: rst
            !! Matrix with an unsymmetric pattern.
        integer :: i, j, q, rows
        rows = size(source%row_indices)-1
        rst = source
        q = 1
        do i = 1, rows
            rst%row_indices(i) = q
            do j = source%row_indices(i), source%row_indices(i+1)-1
                if (source%column_indices(j) == i+2) cycle
                rst%column_indices(q) = source%column_indices(j)
                rst%values(q) = source%values(j)
                q = q+1
            end do
        end do
        rst%row_indices(rows+1) = q
        rst%column_indices = rst%column_indices(:q-1)
        rst%values = rst%values(:q-1)
    end function

    subroutine test_multilevel_shapes()
        !! Order graphs with no connections, one hub, or no useful separator.
        integer, parameter :: order = 600
        real(real64), allocatable, dimension(:,:) :: dense
        real(real64) :: b(order), y(order)
        type(csr_matrix) :: m
        type(sparse_direct_solver) :: shaped
        integer :: i, shape_index, status
        do shape_index = 1, 3
            allocate(dense(order,order), source=0.0d0)
            if (shape_index == 2) then
                dense(1,:) = -1.0d0
                dense(:,1) = -1.0d0
            else if (shape_index == 3) then
                dense = -1.0d0
            end if
            do i = 1, order
                dense(i,i) = real(order,real64)
            end do
            b = sum(dense, dim=2)
            m = dense_to_csr(dense)
            deallocate(dense)
            call shaped%analyze(m, status, ordering='mlnd', &
                matrix_type='positive_definite')
            if (status /= LA_NO_ERROR) error stop 'Shape analysis failed'
            call shaped%factor(m, status)
            if (status /= LA_NO_ERROR) error stop 'Shape factor failed'
            ! The hub must be last: any other place fills the whole factor.
            if (shape_index == 2 .and. &
                shaped%factor_nonzeros() /= 2*order-1) &
                error stop 'The hub was not ordered last'
            call shaped%solve(b, y, status)
            if (status /= LA_NO_ERROR .or. maxval(abs(y-1.0d0)) > 1.0d-11) &
                error stop 'Shape solution is inaccurate'
        end do
    end subroutine

    subroutine test_symmetry_tolerance()
        !! Accept small asymmetry only when the caller allows it.
        type(csr_matrix) :: m
        type(sparse_direct_solver) :: tolerant
        real(real64) :: b(2), y(2)
        integer :: status
        m = dense_to_csr(reshape([4.0d0,1.0d-13,2.0d-13,4.0d0], [2,2]))
        b = 4.0d0
        call tolerant%analyze(m, status, matrix_type='positive_definite')
        if (status /= LA_MATRIX_FORMAT_ERROR) &
            error stop 'Asymmetry was accepted by default'
        call tolerant%analyze(m, status, matrix_type='positive_definite', &
            symmetry_tolerance=1.0d-12)
        if (status /= LA_NO_ERROR) error stop 'Allowed asymmetry was rejected'
        call tolerant%factor(m, status)
        if (status /= LA_NO_ERROR) error stop 'Tolerance was not kept'
        call tolerant%solve(b, y, status)
        if (status /= LA_NO_ERROR .or. maxval(abs(y-1.0d0)) > 1.0d-12) &
            error stop 'Tolerant solution is inaccurate'
        where (m%column_indices == 2 .and. m%values < 1.0d0) &
            m%values = 1.0d-6
        call tolerant%factor(m, status)
        if (status /= LA_MATRIX_FORMAT_ERROR) &
            error stop 'Asymmetry above the tolerance was accepted'
        call tolerant%analyze(m, status, symmetry_tolerance=1.0d-12)
        if (status /= LA_INVALID_INPUT_ERROR) &
            error stop 'LU accepted a symmetry tolerance'
        call tolerant%analyze(m, status, matrix_type='positive_definite', &
            symmetry_tolerance=-1.0d0)
        if (status /= LA_INVALID_INPUT_ERROR) &
            error stop 'Negative symmetry tolerance was accepted'
    end subroutine

    subroutine grid_entry(column, value)
        !! Append one grid coefficient to the current CSR row.
        integer, intent(in) :: column
            !! Column index.
        real(real64), intent(in) :: value
            !! Coefficient value.
        altered%column_indices(p) = column
        altered%values(p) = value
        p = p+1
    end subroutine
end program
