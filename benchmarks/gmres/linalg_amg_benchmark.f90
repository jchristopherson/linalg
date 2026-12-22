! Copyright 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program linalg_amg_benchmark
    !! Compare AMG and ILUT on the interior Q1 hexahedral diffusion operator.
    use iso_fortran_env, only : real64, int64
    use omp_lib, only : omp_get_max_threads, omp_get_wtime
    use linalg, only : csr_matrix, csr_operator, amg_preconditioner, &
        ilu_preconditioner, msr_matrix, iterative_solver_info, &
        sparse_direct_solver, create_empty_csr_matrix, amg_setup, lu_factor, &
        gmres_solve, size
    use linalg_errors, only : LA_NO_ERROR
    implicit none
    type(csr_matrix) :: a
    type(csr_operator) :: op
    type(ilu_preconditioner) :: ilu
    type(msr_matrix) :: factors
    type(iterative_solver_info) :: info
    type(sparse_direct_solver) :: direct
    integer, allocatable, dimension(:) :: ju
    real(real64), allocatable, dimension(:) :: exact, rhs, x, residual
    integer :: grid, n, nnz, i, j, k, dx, dy, dz, row, col, p, flag
    integer :: manhattan
    real(real64) :: t0, setup_time, solve_time, pi, analysis_time
    character(len=32) :: arg, mode, ordering, matrix_type

    grid = 32
    mode = 'both'
    ordering = 'rcm'
    if (command_argument_count() > 3) &
        error stop 'Usage: benchmark [grid] [amg|ilut|both|lu|chol] [ordering]'
    if (command_argument_count() >= 1) then
        call get_command_argument(1, arg)
        read(arg, *, iostat=flag) grid
        if (flag /= 0) error stop 'Invalid grid size'
    end if
    if (command_argument_count() >= 2) call get_command_argument(2, mode)
    if (command_argument_count() >= 3) call get_command_argument(3, ordering)
    if (grid < 2) error stop 'Grid size must be at least two'
    if (int(grid,int64) > (int(huge(n),int64)/21) / &
        int(grid,int64) / int(grid,int64)) &
        error stop 'Grid size is outside CSR index capacity'
    if (mode /= 'amg' .and. mode /= 'ilut' .and. mode /= 'both' .and. &
        mode /= 'lu' .and. mode /= 'chol') &
        error stop 'Mode must be amg, ilut, both, lu, or chol'
    if (ordering /= 'natural' .and. ordering /= 'rcm' .and. &
        ordering /= 'nd' .and. ordering /= 'mlnd') &
        error stop 'Ordering must be natural, rcm, nd, or mlnd'
    n = grid**3
    nnz = 0
    do k = 1, grid
        do j = 1, grid
            do i = 1, grid
                do dz = -1, 1
                    do dy = -1, 1
                        do dx = -1, 1
                            if (.not.valid_offset()) cycle
                            nnz = nnz + 1
                        end do
                    end do
                end do
            end do
        end do
    end do
    a = create_empty_csr_matrix(n, n, nnz)
    allocate(exact(n), rhs(n), ju(n))
    pi = acos(-1.0d0)
    ! Assembled unit-cube Q1 stiffness coefficients: 8/3 on the diagonal,
    ! -1/6 on edge neighbors, -1/12 on corners, and zero on face neighbors.
    p = 1
    do k = 1, grid
        do j = 1, grid
            do i = 1, grid
                row = node(i,j,k)
                a%row_indices(row) = p
                do dz = -1, 1
                    do dy = -1, 1
                        do dx = -1, 1
                            if (.not.valid_offset()) cycle
                            col = node(i+dx,j+dy,k+dz)
                            manhattan = abs(dx)+abs(dy)+abs(dz)
                            a%column_indices(p) = col
                            select case (manhattan)
                            case (0)
                                a%values(p) = 8.0d0/3.0d0
                            case (2)
                                a%values(p) = -1.0d0/6.0d0
                            case (3)
                                a%values(p) = -1.0d0/12.0d0
                            end select
                            p = p+1
                        end do
                    end do
                end do
                exact(row) = sin(pi*real(i,real64)/real(grid+1,real64)) * &
                    sin(pi*real(j,real64)/real(grid+1,real64)) * &
                    sin(pi*real(k,real64)/real(grid+1,real64)) + &
                    0.1d0*sin(real(row,real64)*0.07d0)
            end do
        end do
    end do
    a%row_indices(n+1) = p
    op = csr_operator(a)
    call op%apply(exact, rhs)
    write(*,'(a,i0,a,i0,a,i0)') 'equations: ', n, ', nnz: ', nnz, &
        ', max OpenMP threads: ', omp_get_max_threads()

    if (mode == 'amg' .or. mode == 'both') then
        block
            type(amg_preconditioner) :: amg
            t0 = omp_get_wtime()
            call amg_setup(a, amg, flag)
            setup_time = omp_get_wtime()-t0
            if (flag /= LA_NO_ERROR) then
                print *, 'AMG setup status:', flag
                error stop 'AMG setup failed'
            end if
            t0 = omp_get_wtime()
            call gmres_solve(op, rhs, x, preconditioner=amg, tol=1.0d-8, &
                maxits=300, flag=flag, info=info)
            solve_time = omp_get_wtime()-t0
            call report('AMG')
            write(*,'(a,i0,a,i0)') 'levels: ', amg%level_count(), &
                ', total level matrix nnz: ', amg%operator_nonzeros()
            write(*,'(a,i0)') 'persistent AMG array bytes: ', &
                amg%storage_bytes()
        end block
    end if
    if (mode == 'ilut' .or. mode == 'both') then
        t0 = omp_get_wtime()
        call lu_factor(a, factors, ju, flag=flag)
        if (flag /= LA_NO_ERROR) error stop 'ILUT setup failed'
        ilu = ilu_preconditioner(factors, ju)
        setup_time = omp_get_wtime()-t0
        t0 = omp_get_wtime()
        call gmres_solve(op, rhs, x, preconditioner=ilu, tol=1.0d-8, &
            maxits=300, flag=flag, info=info)
        solve_time = omp_get_wtime()-t0
        call report('ILUT')
        write(*,'(a,i0)') 'factor nnz: ', factors%nnz
        write(*,'(a,i0)') 'ILUT factor array bytes: ', &
            size(factors%values,kind=int64)*(storage_size(0.0d0)/8) + &
            (size(factors%indices,kind=int64)+size(ju,kind=int64))* &
            (storage_size(0)/8)
    end if
    if (mode == 'lu' .or. mode == 'chol') then
        matrix_type = 'general'
        if (mode == 'chol') matrix_type = 'positive_definite'
        t0 = omp_get_wtime()
        call direct%analyze(a, flag, ordering=trim(ordering), &
            matrix_type=trim(matrix_type))
        analysis_time = omp_get_wtime()-t0
        if (flag /= LA_NO_ERROR) then
            print *, 'Direct analysis status:', flag
            error stop 'Direct analysis failed'
        end if
        t0 = omp_get_wtime()
        call direct%factor(a, flag)
        setup_time = omp_get_wtime()-t0
        if (flag /= LA_NO_ERROR) then
            print *, 'Direct factorization status:', flag
            error stop 'Direct factorization failed'
        end if
        allocate(x(n), residual(n))
        t0 = omp_get_wtime()
        call direct%solve(rhs, x, flag)
        solve_time = omp_get_wtime()-t0
        if (flag /= LA_NO_ERROR) error stop 'Direct solve failed'
        call op%apply(x, residual)
        residual = rhs-residual
        write(*,'(a,a,a,a)') 'direct method: ', trim(mode), &
            ', ordering: ', trim(ordering)
        write(*,'(a,es12.4,a,es12.4,a,es12.4)') &
            'analysis (s): ', analysis_time, ', factor (s): ', setup_time, &
            ', solve with refinement (s): ', solve_time
        write(*,'(a,i0,a,es12.4,a,es12.4)') &
            'factor nnz: ', direct%factor_nonzeros(), &
            ', true relative residual: ', norm2(residual)/norm2(rhs), &
            ', relative error: ', norm2(x-exact)/norm2(exact)
        if (norm2(residual)/norm2(rhs) > 1.0d-8) &
            error stop 'Direct solve residual is too large'
    end if

contains

    ! --------------------------------------------------------------------------
    pure function node(ii, jj, kk) result(index)
        !! Map interior grid coordinates to the CSR row.
        integer, intent(in) :: ii
            !! Interior x coordinate.
        integer, intent(in) :: jj
            !! Interior y coordinate.
        integer, intent(in) :: kk
            !! Interior z coordinate.
        integer :: index
            !! One-based row index.
        index = ii + grid*(jj-1) + grid*grid*(kk-1)
    end function

    ! --------------------------------------------------------------------------
    logical function valid_offset() result(valid)
        !! Exclude boundary nodes and analytically zero face coefficients.
        integer :: distance
        distance = abs(dx)+abs(dy)+abs(dz)
        valid = distance /= 1 .and. &
            i+dx >= 1 .and. i+dx <= grid .and. &
            j+dy >= 1 .and. j+dy <= grid .and. &
            k+dz >= 1 .and. k+dz <= grid
    end function

    ! --------------------------------------------------------------------------
    subroutine report(label)
        !! Print verified convergence and the measured setup/solve times.
        character(len=*), intent(in) :: label
            !! Solver name.
        if (flag /= LA_NO_ERROR .or. .not.info%converged) then
            print *, trim(label), ' solve status:', flag
            error stop 'Benchmark solve failed'
        end if
        write(*,'(a,a,a,es12.4,a,es12.4)') trim(label), ': setup ', &
            '', setup_time, ' s, solve ', solve_time
        write(*,'(a,i0,a,i0,a,es12.4,a,es12.4)') &
            'matvecs: ', info%matvecs, ', applies: ', &
            info%preconditioner_applications, ', true relative residual: ', &
            info%residual_norm/norm2(rhs), ', relative error: ', &
            norm2(x-exact)/norm2(exact)
    end subroutine
end program
