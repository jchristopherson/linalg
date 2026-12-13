program linalg_level_benchmark
    use iso_fortran_env, only : int64, real64
    use ieee_arithmetic, only : ieee_is_finite
    use omp_lib, only : omp_get_max_threads, omp_get_num_threads, omp_get_thread_num, omp_get_wtime
    use linalg_sparse_kernels, only : triangular_schedule, msr_schedule_arrays, msr_lu_solve_scheduled, &
        default_triangular_parallel_work
    implicit none

    integer :: width, depth, degree, repeats, n, i, level, k, p, run, status, team_size, tid
    integer :: min_parallel_work
    integer(int64) :: entries, order64
    integer, allocatable :: indices(:), ju(:)
    real(real64), allocatable :: values(:), expected(:), ux(:), rhs(:), sol(:,:)
    real(real64) :: t0, elapsed, err, weight
    character(len=32) :: arg, mode
    type(triangular_schedule) :: sched

    width = 256
    depth = 256
    degree = 1
    repeats = 100
    mode = 'normal'
    min_parallel_work = default_triangular_parallel_work
    if (command_argument_count() > 6) &
        error stop 'Usage: level_benchmark [width] [depth] [degree] [repeats] [normal|outer] [min_work]'
    if (command_argument_count() >= 1) then
        call get_command_argument(1, arg)
        read(arg, *, iostat=status) width
        if (status /= 0) error stop 'Invalid width'
    end if
    if (command_argument_count() >= 2) then
        call get_command_argument(2, arg)
        read(arg, *, iostat=status) depth
        if (status /= 0) error stop 'Invalid depth'
    end if
    if (command_argument_count() >= 3) then
        call get_command_argument(3, arg)
        read(arg, *, iostat=status) degree
        if (status /= 0) error stop 'Invalid degree'
    end if
    if (command_argument_count() >= 4) then
        call get_command_argument(4, arg)
        read(arg, *, iostat=status) repeats
        if (status /= 0) error stop 'Invalid repetitions'
    end if
    if (command_argument_count() >= 5) call get_command_argument(5, mode)
    if (command_argument_count() >= 6) then
        call get_command_argument(6, arg)
        read(arg, *, iostat=status) min_parallel_work
        if (status /= 0 .or. min_parallel_work < 0) error stop 'Invalid work threshold'
    end if
    if (mode /= 'normal' .and. mode /= 'outer') error stop 'Invalid mode'
    if (width < 1 .or. depth < 2 .or. depth > 100000 .or. degree < 0 .or. &
        degree >= depth .or. degree > 1024 .or. repeats < 1) error stop 'Arguments out of range'
    order64 = int(width, int64)*int(depth, int64)
    if (order64 > int(huge(n), int64)) error stop 'Order too large'
    entries = 0_int64
    do level = 0, depth-1
        entries = entries + 2_int64*int(width, int64)*min(level, degree)
    end do
    if (order64 + 1_int64 + entries >= int(huge(n), int64)) error stop 'Factor storage too large'
    n = int(order64)
    allocate(indices(n+1+int(entries)), values(n+1+int(entries)), ju(n), &
        expected(n), ux(n), rhs(n))
    if (mode == 'outer') then
        allocate(sol(n, omp_get_max_threads()))
    else
        allocate(sol(n, 1))
    end if
    values = 0.0d0
    values(:n) = 0.5d0
    weight = 0.0d0
    if (degree > 0) weight = 0.25d0 / real(degree, real64)
    p = n+2
    do i = 1, n
        level = (i-1)/width
        indices(i) = p
        do k = 1, min(level, degree)
            indices(p) = i-k*width
            values(p) = weight
            p = p+1
        end do
        ju(i) = p
        do k = 1, min(depth-level-1, degree)
            indices(p) = i+k*width
            values(p) = -weight
            p = p+1
        end do
    end do
    indices(n+1) = p
    expected = [(1.0d0 + 0.1d0*sin(real(i, real64)*0.07d0), i=1,n)]
    do i = 1, n
        ux(i) = 2.0d0*expected(i)
        do k = ju(i), indices(i+1)-1
            ux(i) = ux(i) + values(k)*expected(indices(k))
        end do
    end do
    do i = 1, n
        rhs(i) = ux(i)
        do k = indices(i), ju(i)-1
            rhs(i) = rhs(i) + values(k)*ux(indices(k))
        end do
    end do
    call msr_schedule_arrays(n, indices, ju, sched, min_parallel_work)
    team_size = 1
    !$omp parallel default(shared)
    !$omp single
    team_size = omp_get_num_threads()
    !$omp end single
    !$omp end parallel
    t0 = omp_get_wtime()
    if (mode == 'outer') then
        !$omp parallel default(shared) private(run, tid)
        tid = omp_get_num_threads()
        !$omp single
        team_size = tid
        !$omp end single
        tid = omp_get_thread_num() + 1
        do run = 1, repeats
            call msr_lu_solve_scheduled(n, rhs, sol(:,tid), values, indices, ju, sched)
        end do
        !$omp end parallel
    else
        do run = 1, repeats
            call msr_lu_solve_scheduled(n, rhs, sol(:,1), values, indices, ju, sched)
        end do
    end if
    elapsed = (omp_get_wtime()-t0)/real(repeats, real64)
    err = 0.0d0
    do i = 1, merge(team_size, 1, mode == 'outer')
        if (.not.all(ieee_is_finite(sol(:,i)))) error stop 'Nonfinite solution'
        err = max(err, maxval(abs(sol(:,i)-expected)))
    end do
    if (.not.ieee_is_finite(err) .or. err > 1.0d-11) error stop 'Triangular solve mismatch'
    write(*, '(4(a,i0))') 'width: ', width, ', depth: ', depth, ', degree: ', degree, ', equations: ', n
    write(*, '(a,i0,a,i0,a,i0)') 'max threads: ', omp_get_max_threads(), ', observed team: ', team_size, &
        ', factor off-diagonals: ', entries
    write(*, '(a,i0,a,i0)') 'forward levels: ', size(sched%fwd_ptr)-1, &
        ', backward levels: ', size(sched%bwd_ptr)-1
    write(*, '(a,i0)') 'minimum parallel work: ', min_parallel_work
    write(*, '(a,i0,a,i0)') 'work-eligible forward levels: ', count(sched%fwd_parallel), &
        ', backward levels: ', count(sched%bwd_parallel)
    if (mode == 'outer') then
        write(*, '(a,es12.4,a,es12.4)') 'wall per concurrent batch (s): ', elapsed, &
            ', throughput time per solve (s): ', elapsed/real(team_size, real64)
    else
        write(*, '(a,es12.4)') 'mean solve (s): ', elapsed
    end if
    write(*, '(a,es12.4)') 'max solution error: ', err
end program
