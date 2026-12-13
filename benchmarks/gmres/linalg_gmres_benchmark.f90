program linalg_gmres_benchmark
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_finite
    use omp_lib, only : omp_get_max_threads, omp_get_num_threads, omp_get_num_procs, omp_get_wtime
    use linalg
    use linalg_errors, only : LA_NO_ERROR
    use linalg_sparse, only : validate_csr_storage, validate_msr_lu
    use linalg_sparse_kernels, only : triangular_schedule, msr_schedule_arrays
    implicit none

    integer, parameter :: wide_level_rows = 256
    integer :: grid, repeats, applications, n, nnz, i, j, k, row, flag, run, team_size
    integer :: fwd_max, bwd_max, fwd_wide, bwd_wide
    integer :: min_parallel_work
    integer, allocatable :: rows(:), cols(:), ju(:), ju_copy(:)
    real(real64), allocatable :: values(:), exact(:), rhs(:), x(:), work(:)
    real(real64) :: t0, setup_time, apply_time, solve_time, residual, error, drop_tol, tol, elapsed
    real(real64) :: west, east, south, north, diagonal
    character(len=32) :: problem, arg
    type(csr_matrix) :: a, matrix_copy
    type(msr_matrix) :: factors, factors_copy
    type(triangular_schedule) :: sched
    type(csr_operator) :: op
    type(ilu_preconditioner) :: pre
    type(sparse_lu_factorization) :: solver
    type(iterative_solver_info) :: info

    grid = 80
    problem = 'diffusion'
    repeats = 3
    applications = 200
    drop_tol = sqrt(epsilon(0.0d0))
    tol = 1.0d-8
    min_parallel_work = default_triangular_parallel_work
    if (command_argument_count() > 7) &
        error stop 'Usage: benchmark [grid] [problem] [solves] [applies] [drop] [tol] [min_work]'
    if (command_argument_count() >= 1) then
        call get_command_argument(1, arg)
        read(arg, *, iostat=flag) grid
        if (flag /= 0) error stop 'Invalid grid size'
    end if
    if (command_argument_count() >= 2) call get_command_argument(2, problem)
    if (command_argument_count() >= 3) then
        call get_command_argument(3, arg)
        read(arg, *, iostat=flag) repeats
        if (flag /= 0) error stop 'Invalid solve count'
    end if
    if (command_argument_count() >= 4) then
        call get_command_argument(4, arg)
        read(arg, *, iostat=flag) applications
        if (flag /= 0) error stop 'Invalid application count'
    end if
    if (command_argument_count() >= 5) then
        call get_command_argument(5, arg)
        read(arg, *, iostat=flag) drop_tol
        if (flag /= 0) error stop 'Invalid drop tolerance'
    end if
    if (command_argument_count() >= 6) then
        call get_command_argument(6, arg)
        read(arg, *, iostat=flag) tol
        if (flag /= 0) error stop 'Invalid GMRES tolerance'
    end if
    if (command_argument_count() >= 7) then
        call get_command_argument(7, arg)
        read(arg, *, iostat=flag) min_parallel_work
        if (flag /= 0 .or. min_parallel_work < 0) error stop 'Invalid work threshold'
    end if
    if (grid < 2 .or. grid > 10000 .or. repeats < 1 .or. applications < 1) &
        error stop 'Grid must be 2..10000 and counts must be positive'
    if (.not.ieee_is_finite(drop_tol) .or. .not.ieee_is_finite(tol)) error stop 'Tolerances must be finite'
    if (drop_tol < 0.0d0 .or. tol < epsilon(tol) .or. tol >= 1.0d0) error stop 'Tolerances out of range'
    team_size = 1
    !$omp parallel default(shared)
    !$omp single
    team_size = omp_get_num_threads()
    !$omp end single
    !$omp end parallel
    select case (trim(problem))
    case ('diffusion', 'chains')
        west = -1.0d0
        east = -1.0d0
        south = -1.0d0
        north = -1.0d0
        diagonal = 4.1d0
    case ('convection')
        west = -2.0d0
        east = -0.5d0
        south = -1.5d0
        north = -0.5d0
        diagonal = 4.6d0
    case default
        error stop 'Problem must be diffusion, convection, or chains'
    end select

    n = grid * grid
    allocate(rows(5*n), cols(5*n), values(5*n), ju(n), exact(n), rhs(n), work(n))
    nnz = 0
    do j = 1, grid
        do i = 1, grid
            row = (j-1)*grid + i
            call add(row, row, diagonal)
            if (i > 1) call add(row, row-1, west)
            if (i < grid) call add(row, row+1, east)
            if (trim(problem) /= 'chains') then
                if (j > 1) call add(row, row-grid, south)
                if (j < grid) call add(row, row+grid, north)
            end if
            exact(row) = 1.0d0 + sin(real(i, real64)*0.07d0) * cos(real(j, real64)*0.05d0)
        end do
    end do
    a = create_csr_matrix(n, n, rows(:nnz), cols(:nnz), values(:nnz))
    op = csr_operator(a)
    call op%apply(exact, rhs)
    t0 = omp_get_wtime()
    call lu_factor(a, factors, ju, droptol=drop_tol, flag=flag)
    if (flag /= LA_NO_ERROR) error stop 'ILUT factorization failed'
    pre = ilu_preconditioner(factors, ju, min_parallel_work)
    setup_time = omp_get_wtime() - t0

    t0 = omp_get_wtime()
    do k = 1, applications
        call pre%apply(rhs, work)
    end do
    apply_time = (omp_get_wtime() - t0) / real(applications, real64)
    if (.not.all(abs(work) < huge(0.0d0))) error stop 'Nonfinite ILUT result'

    write(*, '(a,1x,a,a,i0)') 'problem:', trim(problem), ', grid: ', grid
    write(*, '(a,i0,a,i0,a,i0)') 'max threads: ', omp_get_max_threads(), &
        ', observed team: ', team_size, ', available processors: ', omp_get_num_procs()
    write(*, '(a,i0,a,i0,a,i0)') 'equations: ', n, ', matrix nnz: ', nnz, ', factor nnz: ', factors%nnz
    write(*, '(a,es12.4,a,es12.4)') 'drop tolerance: ', drop_tol, ', GMRES tolerance: ', tol
    write(*, '(a,i0)') 'minimum parallel work: ', min_parallel_work
    write(*, '(a,es12.4,a,es12.4)') 'factor+prepare (s): ', setup_time, ', ILUT apply (s): ', apply_time
    t0 = omp_get_wtime()
    do run = 1, repeats
        pre = ilu_preconditioner(factors, ju, min_parallel_work)
    end do
    write(*, '(a,es12.4)') 'mean preconditioner preparation (s): ', (omp_get_wtime() - t0) / real(repeats, real64)

    t0 = omp_get_wtime()
    do run = 1, repeats
        flag = validate_csr_storage(a)
        if (flag /= LA_NO_ERROR) error stop 'CSR validation failed'
        flag = validate_msr_lu(factors, ju)
        if (flag /= LA_NO_ERROR) error stop 'ILUT validation failed'
    end do
    write(*, '(a,es12.4)') 'mean CSR and ILUT validation (s): ', (omp_get_wtime() - t0) / real(repeats, real64)
    t0 = omp_get_wtime()
    do run = 1, repeats
        matrix_copy = a
    end do
    if (matrix_copy%row_indices(n+1) /= a%row_indices(n+1)) error stop 'CSR copy failed'
    write(*, '(a,es12.4)') 'mean CSR copy (s): ', (omp_get_wtime() - t0) / real(repeats, real64)
    t0 = omp_get_wtime()
    do run = 1, repeats
        factors_copy = factors
        ju_copy = ju
    end do
    if (factors_copy%values(1) /= factors%values(1) .or. ju_copy(n) /= ju(n)) error stop 'ILUT copy failed'
    write(*, '(a,es12.4)') 'mean ILUT and pointer copy (s): ', (omp_get_wtime() - t0) / real(repeats, real64)
    t0 = omp_get_wtime()
    do run = 1, repeats
        call msr_schedule_arrays(n, factors%indices, ju, sched, min_parallel_work)
    end do
    if (sched%fwd_ptr(size(sched%fwd_ptr)) /= n+1 .or. &
        sched%bwd_ptr(size(sched%bwd_ptr)) /= n+1) error stop 'Schedule failed'
    write(*, '(a,es12.4)') 'mean schedule construction (s): ', (omp_get_wtime() - t0) / real(repeats, real64)
    fwd_max = maxval(sched%fwd_ptr(2:) - sched%fwd_ptr(:size(sched%fwd_ptr)-1))
    bwd_max = maxval(sched%bwd_ptr(2:) - sched%bwd_ptr(:size(sched%bwd_ptr)-1))
    fwd_wide = count(sched%fwd_ptr(2:) - sched%fwd_ptr(:size(sched%fwd_ptr)-1) >= wide_level_rows)
    bwd_wide = count(sched%bwd_ptr(2:) - sched%bwd_ptr(:size(sched%bwd_ptr)-1) >= wide_level_rows)
    write(*, '(a,i0,a,i0,a,i0)') 'forward levels: ', size(sched%fwd_ptr)-1, &
        ', max width: ', fwd_max, ', levels >= 256: ', fwd_wide
    write(*, '(a,i0,a,i0,a,i0)') 'backward levels: ', size(sched%bwd_ptr)-1, &
        ', max width: ', bwd_max, ', levels >= 256: ', bwd_wide
    write(*, '(a,i0,a,i0)') 'work-eligible forward levels: ', count(sched%fwd_parallel), &
        ', backward levels: ', count(sched%bwd_parallel)
    matrix_copy = csr_matrix()
    factors_copy = msr_matrix()
    deallocate(ju_copy)
    sched = triangular_schedule()

    elapsed = 0.0d0
    do run = 1, repeats
        t0 = omp_get_wtime()
        call gmres_solve(op, rhs, x, preconditioner=pre, tol=tol, im=min(n,30), maxits=500, flag=flag, info=info)
        solve_time = omp_get_wtime() - t0
        elapsed = elapsed + solve_time
        if (flag /= LA_NO_ERROR .or. .not.info%converged) error stop 'GMRES failed'
        call op%apply(x, work)
        residual = norm2(rhs-work) / norm2(rhs)
        error = norm2(x-exact) / norm2(exact)
        write(*, '(a,i0,a,f10.5,2(a,i0),2(a,es12.4))') 'run ', run, ': solve (s): ', solve_time, &
            ', matvecs: ', info%matvecs, ', ILUT applies: ', info%preconditioner_applications, &
            ', relative residual: ', residual, ', relative error: ', error
        if (.not.ieee_is_finite(residual) .or. residual > tol) error stop 'Residual exceeds tolerance'
    end do
    write(*, '(a,es12.4)') 'mean operator solve (s): ', elapsed / real(repeats, real64)
    elapsed = 0.0d0
    do run = 1, repeats
        t0 = omp_get_wtime()
        call pgmres_solve(a, factors, ju, rhs, x, tol=tol, im=min(n,30), maxits=500, &
            flag=flag, min_parallel_work=min_parallel_work)
        elapsed = elapsed + omp_get_wtime() - t0
        if (flag /= LA_NO_ERROR) error stop 'CSR GMRES failed'
        call op%apply(x, work)
        residual = norm2(rhs-work) / norm2(rhs)
        if (.not.ieee_is_finite(residual) .or. residual > tol) error stop 'CSR residual exceeds tolerance'
    end do
    write(*, '(a,es12.4,a,es12.4)') 'mean CSR solve (s): ', elapsed / real(repeats, real64), &
        ', relative residual: ', residual
    solver = sparse_lu_factorization(a, droptol=drop_tol, tol=tol, im=min(n,30), &
        maxits=500, min_parallel_work=min_parallel_work)
    call solver%factor(flag)
    if (flag /= LA_NO_ERROR) error stop 'Sparse solver factorization failed'
    elapsed = 0.0d0
    do run = 1, repeats
        t0 = omp_get_wtime()
        call solver%solve_prepared(rhs, x, flag)
        elapsed = elapsed + omp_get_wtime() - t0
        if (flag /= LA_NO_ERROR) error stop 'Sparse solver GMRES failed'
        call op%apply(x, work)
        residual = norm2(rhs-work) / norm2(rhs)
        if (.not.ieee_is_finite(residual) .or. residual > tol) error stop 'Sparse solver residual exceeds tolerance'
    end do
    write(*, '(a,es12.4,a,es12.4)') 'mean prepared sparse solve (s): ', elapsed / real(repeats, real64), &
        ', relative residual: ', residual
contains
    subroutine add(r, c, value)
        integer, intent(in) :: r, c
        real(real64), intent(in) :: value
        nnz = nnz + 1
        rows(nnz) = r
        cols(nnz) = c
        values(nnz) = value
    end subroutine
end program
