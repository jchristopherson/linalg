! Copyright 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program test_amg
    !! Test coarse solves, invalid matrices, multilevel GMRES, and concurrency.
    use iso_fortran_env, only : real64, int64
    use omp_lib, only : omp_get_max_threads, omp_set_num_threads
    use linalg_sparse, only : csr_matrix, create_empty_csr_matrix, &
        dense_to_csr, csr_to_dense, csr_matmul_checked, &
        csr_transpose_checked, csr_indexed_matmul_checked
    use linalg_sparse_kernels, only : csr_row_pointer_fits
    use linalg_iterative_solvers, only : csr_operator, gmres_solve, &
        iterative_solver_info
    use linalg_amg, only : amg_preconditioner, amg_setup, &
        elasticity_amg_setup, AMG_RESTRICTION_TRANSPOSE, &
        AMG_RESTRICTION_INDEXED, AMG_RESTRICTION_SCATTER
    use linalg_errors, only : LA_NO_ERROR, LA_POSITIVE_DEFINITE_ERROR, &
        LA_MATRIX_NOT_SQUARE_ERROR, LA_INVALID_INPUT_ERROR, &
        LA_MATRIX_DIMENSION_ERROR
    implicit none
    type(csr_matrix) :: a
    type(csr_operator) :: op
    type(amg_preconditioner) :: pre
    type(iterative_solver_info) :: info
    integer :: flag, i, j, k, row, p, grid, n, errors
    real(real64), allocatable, dimension(:) :: b, x, exact, result

    call omp_set_num_threads(min(4, omp_get_max_threads()))
    call test_checked_products()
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
    call test_restriction_modes(a, b)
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
    call test_parallel_restriction()
    call test_elasticity(2, 12, .false.)
    call test_elasticity(3, 5, .false.)
    call test_elasticity(3, 5, .true.)
    print *, 'AMG passed; levels, matvecs, maximum threads:', &
        pre%level_count(), info%matvecs, omp_get_max_threads()

contains
    ! --------------------------------------------------------------------------
    subroutine test_checked_products()
        !! Check exact structural counting, pointer bounds, and CSR ownership.
        type(csr_matrix) :: left, right, product, transposed, mismatch
        real(real64) :: expected(3,3)
        integer :: status, limit

        left = create_empty_csr_matrix(3, 3, 5)
        left%row_indices = [1,4,4,6]
        left%column_indices = [3,1,2,2,1]
        left%values = [1.0d0,2.0d0,-1.0d0,0.0d0,1.0d0]
        right = create_empty_csr_matrix(3, 3, 6)
        right%row_indices = [1,3,5,7]
        right%column_indices = [2,1,1,3,1,2]
        right%values = [2.0d0,1.0d0,1.0d0,-1.0d0,-1.0d0,1.0d0]
        expected = reshape([0.0d0,0.0d0,1.0d0, &
            5.0d0,0.0d0,2.0d0,1.0d0,0.0d0,0.0d0], [3,3])
        call csr_matmul_checked(left, right, product, status)
        if (status /= LA_NO_ERROR) error stop 'Checked CSR product failed'
        if (size(product%values) /= 6 .or. &
            any(product%row_indices /= [1,4,4,7])) &
            error stop 'CSR product symbolic count is incorrect'
        if (any(csr_to_dense(product) /= expected)) &
            error stop 'Checked CSR product values are incorrect'
        call csr_indexed_matmul_checked(left%values(5:1:-1), &
            left%column_indices, left%row_indices, [5,4,3,2,1], &
            right, product, status)
        if (status /= LA_NO_ERROR) error stop 'Indexed CSR product failed'
        if (any(csr_to_dense(product) /= expected)) &
            error stop 'Indexed CSR product values are incorrect'
        call csr_transpose_checked(product, transposed, status)
        if (status /= LA_NO_ERROR) error stop 'Checked CSR transpose failed'
        if (any(csr_to_dense(transposed) /= transpose(expected))) &
            error stop 'Checked CSR transpose values are incorrect'
        product%values = 0.0d0
        if (any(csr_to_dense(transposed) /= transpose(expected))) &
            error stop 'Checked CSR transpose does not own its storage'
        mismatch = create_empty_csr_matrix(2, 3, 0)
        call csr_matmul_checked(left, mismatch, product, status)
        if (status /= LA_MATRIX_DIMENSION_ERROR .or. &
            allocated(product%values)) &
            error stop 'Checked CSR product accepted incompatible dimensions'
        limit = huge(limit)
        if (.not.csr_row_pointer_fits(limit-1, 1) .or. &
            csr_row_pointer_fits(limit-1, 2)) &
            error stop 'CSR pointer capacity check is incorrect'
    end subroutine

    ! --------------------------------------------------------------------------
    subroutine test_restriction_modes(matrix, rhs)
        !! Compare scalar restriction strategies and concurrent applications.
        type(csr_matrix), intent(in) :: matrix
            !! Multilevel scalar SPD system.
        real(real64), intent(in), dimension(:) :: rhs
            !! Fine-level test vector.
        type(amg_preconditioner) :: tested
        real(real64), allocatable, dimension(:) :: reference, action, local
        integer(int64) :: stored(3)
        integer :: mode, status, failures, count_threads

        allocate(reference(size(rhs)), action(size(rhs)))
        count_threads = min(4, omp_get_max_threads())
        do mode = AMG_RESTRICTION_TRANSPOSE, AMG_RESTRICTION_SCATTER
            call amg_setup(matrix, tested, status, restriction=mode)
            if (status /= LA_NO_ERROR) error stop 'Restriction setup failed'
            stored(mode) = tested%storage_bytes()
            call omp_set_num_threads(1)
            call tested%apply(rhs, action)
            if (mode == AMG_RESTRICTION_TRANSPOSE) then
                reference = action
            else if (norm2(action-reference) > 1.0d-11*norm2(reference)) then
                error stop 'Restriction strategies disagree in serial'
            end if
            call omp_set_num_threads(count_threads)
            call tested%apply(rhs, action)
            if (norm2(action-reference) > 1.0d-11*norm2(reference)) &
                error stop 'Parallel restriction differs from serial'
            failures = 0
            !$omp parallel default(shared) private(local) &
            !$omp reduction(+:failures) num_threads(count_threads)
            allocate(local(size(rhs)))
            call tested%apply(rhs, local)
            if (norm2(local-reference) > 1.0d-11*norm2(reference)) &
                failures = failures+1
            deallocate(local)
            !$omp end parallel
            if (failures /= 0) error stop 'Concurrent restriction differs'
        end do
        if (stored(AMG_RESTRICTION_SCATTER) >= &
            stored(AMG_RESTRICTION_INDEXED) .or. &
            stored(AMG_RESTRICTION_INDEXED) >= &
            stored(AMG_RESTRICTION_TRANSPOSE)) &
            error stop 'Restriction storage accounting is incorrect'
        call amg_setup(matrix, tested, status, restriction=-1)
        if (status /= LA_INVALID_INPUT_ERROR .or. tested%size(1) /= 0) &
            error stop 'AMG accepted an invalid restriction strategy'
    end subroutine

    ! --------------------------------------------------------------------------
    subroutine test_parallel_restriction()
        !! Exercise parallel indexed and scatter restriction on a long chain.
        integer, parameter :: order = 100001
        type(csr_matrix) :: matrix
        type(amg_preconditioner) :: tested
        real(real64), allocatable, dimension(:) :: rhs, reference, action
        integer :: i, entry, mode, status, threads, repetition

        threads = min(4, omp_get_max_threads())
        if (threads < 2) return
        matrix = create_empty_csr_matrix(order, order, 3*order-2)
        allocate(rhs(order), reference(order), action(order))
        entry = 1
        do i = 1, order
            matrix%row_indices(i) = entry
            if (i > 1) then
                matrix%column_indices(entry) = i-1
                matrix%values(entry) = -1.0d0
                entry = entry+1
            end if
            matrix%column_indices(entry) = i
            matrix%values(entry) = 2.5d0
            entry = entry+1
            if (i < order) then
                matrix%column_indices(entry) = i+1
                matrix%values(entry) = -1.0d0
                entry = entry+1
            end if
            rhs(i) = sin(real(i,real64)*0.01d0)
        end do
        matrix%row_indices(order+1) = entry
        call amg_setup(matrix, tested, status)
        if (status /= LA_NO_ERROR) error stop 'Chain AMG setup failed'
        call omp_set_num_threads(1)
        call tested%apply(rhs, reference)
        call omp_set_num_threads(threads)
        do mode = AMG_RESTRICTION_INDEXED, AMG_RESTRICTION_SCATTER
            call amg_setup(matrix, tested, status, restriction=mode)
            if (status /= LA_NO_ERROR) &
                error stop 'Parallel restriction setup failed'
            do repetition = 1, 3
                call tested%apply(rhs, action)
                if (norm2(action-reference) > 1.0d-11*norm2(reference)) &
                    error stop 'Parallel restriction is inaccurate'
            end do
        end do
    end subroutine

    ! --------------------------------------------------------------------------
    subroutine test_elasticity(dim, width, retain_constraints)
        !! Check both elasticity setup forms on a constrained spring lattice.
        integer, intent(in) :: dim
            !! Spatial dimension, either two or three.
        integer, intent(in) :: width
            !! Nodes per spatial dimension.
        logical, intent(in) :: retain_constraints
            !! Retain constrained components as identity rows when true.
        type(csr_matrix) :: stiffness
        type(csr_operator) :: stiffness_op
        type(amg_preconditioner) :: elastic
        type(iterative_solver_info) :: details
        integer, allocatable, dimension(:,:) :: equation
        integer, allocatable, dimension(:) :: node_ids, component_ids
        logical, allocatable, dimension(:,:) :: fixed
        real(real64), allocatable, dimension(:,:) :: dense, coords, modes
        real(real64), allocatable, dimension(:) :: solution, rhs, expected, &
            full_action, reduced_action
        real(real64) :: direction(3), coefficient, length
        integer :: nodes_count, n, node, other, ix, iy, iz, dx, dy, dz, &
            jx, jy, jz, c, e, r, s, status, test_case, offset, strategy

        nodes_count = width**dim
        offset = 1000
        allocate(equation(dim,nodes_count), fixed(dim,nodes_count), &
            coords(dim,nodes_count+offset))
        equation = 0
        fixed = .false.
        coords = 0.0d0
        n = 0
        do node = 1, nodes_count
            ix = mod(node-1,width)
            iy = mod((node-1)/width,width)
            iz = (node-1)/(width*width)
            coords(1,node+offset) = real(ix,real64)
            coords(2,node+offset) = real(iy,real64)
            if (dim == 3) coords(3,node+offset) = real(iz,real64)
            do c = 1, dim
                fixed(c,node) = ix == 0 .or. (ix == 1 .and. iy == 0 .and. &
                    iz == 0 .and. c == 1)
                if (fixed(c,node) .and. .not.retain_constraints) cycle
                n = n + 1
                equation(c,node) = n
            end do
        end do
        where (equation > 0) equation = n+1-equation
        allocate(dense(n,n), node_ids(n), component_ids(n), &
            modes(n,3*(dim-1)+1), expected(n), rhs(n), &
            full_action(n), reduced_action(n))
        dense = 0.0d0
        modes = 0.0d0
        do node = 1, nodes_count
            do c = 1, dim
                r = equation(c,node)
                if (r == 0) cycle
                node_ids(r) = node+offset
                component_ids(r) = c
                if (.not.fixed(c,node)) modes(r,c) = 1.0d0
                if (fixed(c,node)) then
                    dense(r,r) = 1.0d0
                else if (dim == 2) then
                    if (c == 1) modes(r,3) = -coords(2,node+offset)
                    if (c == 2) modes(r,3) = coords(1,node+offset)
                else
                    if (c == 1) then
                        modes(r,5) = coords(3,node+offset)
                        modes(r,6) = -coords(2,node+offset)
                    else if (c == 2) then
                        modes(r,4) = -coords(3,node+offset)
                        modes(r,6) = coords(1,node+offset)
                    else
                        modes(r,4) = coords(2,node+offset)
                        modes(r,5) = -coords(1,node+offset)
                    end if
                end if
                expected(r) = sin(0.13d0*real(r,real64)) + &
                    0.2d0*cos(0.03d0*real(r,real64))
            end do
        end do
        ! A duplicate candidate exercises rank-deficient local bases.
        modes(:,size(modes,2)) = modes(:,1)
        ! Central-force edges and diagonals preserve rigid-body motions.
        do node = 1, nodes_count
            ix = mod(node-1,width)
            iy = mod((node-1)/width,width)
            iz = (node-1)/(width*width)
            do dz = -1, 1
                if (dim == 2 .and. dz /= 0) cycle
                do dy = -1, 1
                    do dx = -1, 1
                        jx = ix+dx
                        jy = iy+dy
                        jz = iz+dz
                        if (jx < 0 .or. jx >= width .or. &
                            jy < 0 .or. jy >= width .or. &
                            jz < 0 .or. (dim == 3 .and. jz >= width)) cycle
                        other = 1+jx+width*jy+width*width*jz
                        if (other <= node) cycle
                        direction = [real(dx,real64), real(dy,real64), &
                            real(dz,real64)]
                        length = norm2(direction)
                        direction = direction/length
                        do c = 1, dim
                            do e = 1, dim
                                coefficient = direction(c)*direction(e)
                                r = equation(c,node)
                                s = equation(e,node)
                                if (fixed(c,node)) r = 0
                                if (fixed(e,node)) s = 0
                                if (r > 0 .and. s > 0) &
                                    dense(r,s) = dense(r,s)+coefficient
                                r = equation(c,other)
                                s = equation(e,other)
                                if (fixed(c,other)) r = 0
                                if (fixed(e,other)) s = 0
                                if (r > 0 .and. s > 0) &
                                    dense(r,s) = dense(r,s)+coefficient
                                r = equation(c,node)
                                s = equation(e,other)
                                if (fixed(c,node)) r = 0
                                if (fixed(e,other)) s = 0
                                if (r > 0 .and. s > 0) &
                                    dense(r,s) = dense(r,s)-coefficient
                                r = equation(c,other)
                                s = equation(e,node)
                                if (fixed(c,other)) r = 0
                                if (fixed(e,node)) s = 0
                                if (r > 0 .and. s > 0) &
                                    dense(r,s) = dense(r,s)-coefficient
                            end do
                        end do
                    end do
                end do
            end do
        end do
        stiffness = dense_to_csr(dense)
        stiffness_op = csr_operator(stiffness)
        call stiffness_op%apply(expected, rhs)
        do test_case = 1, 2
            do strategy = AMG_RESTRICTION_TRANSPOSE, AMG_RESTRICTION_SCATTER
                if (test_case == 1) then
                    call elasticity_amg_setup(stiffness, elastic, status, &
                        node_ids, coordinates=coords, &
                        components=component_ids, restriction=strategy)
                else
                    call elasticity_amg_setup(stiffness, elastic, status, &
                        node_ids, candidates=modes, restriction=strategy)
                end if
                if (status /= LA_NO_ERROR .or. elastic%level_count() < 2) then
                    print *, 'Elasticity setup status, dim, case, retained:', &
                        status, dim, test_case, retain_constraints
                    error stop 'Elasticity AMG setup failed'
                end if
                call elastic%apply(rhs, reduced_action)
                if (strategy == AMG_RESTRICTION_TRANSPOSE) then
                    full_action = reduced_action
                else if (norm2(full_action-reduced_action) > &
                    1.0d-11*norm2(full_action)) then
                    error stop 'Elasticity restriction strategies disagree'
                end if
                call gmres_solve(stiffness_op, rhs, solution, &
                    preconditioner=elastic, tol=1.0d-9, maxits=300, &
                    flag=status, info=details)
                if (status /= LA_NO_ERROR .or. .not.details%converged) then
                    print *, 'Elasticity solve status, dimension:', status, dim
                    error stop 'Elasticity AMG solve failed'
                end if
                if (norm2(solution-expected)/norm2(expected) > 1.0d-6) &
                    error stop 'Elasticity AMG solution is inaccurate'
            end do
        end do
        call elastic%apply(rhs, full_action)
        call elastic%apply(expected, reduced_action)
        if (dot_product(rhs,full_action) <= 0.0d0) &
            error stop 'Elasticity AMG action is not positive'
        if (abs(dot_product(expected,full_action) - &
            dot_product(rhs,reduced_action)) > &
            1.0d-10*norm2(rhs)*norm2(reduced_action)) &
            error stop 'Elasticity AMG action is not symmetric'
        call elasticity_amg_setup(stiffness, elastic, status, node_ids, &
            candidates=modes(:,1:dim))
        if (status /= LA_NO_ERROR) &
            error stop 'Translation-only elasticity AMG setup failed'
        call elastic%apply(rhs, reduced_action)
        if (norm2(full_action-reduced_action) <= 1.0d-8*norm2(full_action)) &
            error stop 'Elasticity AMG ignored supplied candidates'
        call elasticity_amg_setup(stiffness, elastic, status, node_ids, &
            candidates=modes, restriction=-1)
        if (status /= LA_INVALID_INPUT_ERROR .or. elastic%size(1) /= 0) &
            error stop 'Elasticity AMG accepted an invalid restriction'
        call elasticity_amg_setup(stiffness, elastic, status, node_ids, &
            coordinates=coords, components=component_ids, candidates=modes)
        if (status /= LA_INVALID_INPUT_ERROR .or. elastic%size(1) /= 0) &
            error stop 'Elasticity AMG accepted conflicting inputs'
        call elasticity_amg_setup(stiffness, elastic, status, node_ids(:n-1), &
            candidates=modes)
        if (status /= LA_MATRIX_DIMENSION_ERROR) &
            error stop 'Elasticity AMG accepted an invalid node mapping'
        c = component_ids(1)
        component_ids(1) = dim+1
        call elasticity_amg_setup(stiffness, elastic, status, node_ids, &
            coordinates=coords, components=component_ids)
        if (status /= LA_INVALID_INPUT_ERROR) &
            error stop 'Elasticity AMG accepted an invalid component'
        component_ids(1) = c
        do r = 1, n-1
            if (node_ids(r) == node_ids(r+1)) exit
        end do
        if (r >= n) error stop 'Elasticity test has no multi-component node'
        component_ids(r) = component_ids(r+1)
        call elasticity_amg_setup(stiffness, elastic, status, node_ids, &
            coordinates=coords, components=component_ids)
        if (status /= LA_INVALID_INPUT_ERROR) &
            error stop 'Elasticity AMG accepted a duplicate component'
        modes = 0.0d0
        call elasticity_amg_setup(stiffness, elastic, status, node_ids, &
            candidates=modes)
        if (status /= LA_INVALID_INPUT_ERROR) &
            error stop 'Elasticity AMG accepted zero candidate vectors'
    end subroutine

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
