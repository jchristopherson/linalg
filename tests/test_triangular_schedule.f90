program test_triangular_schedule
    use iso_fortran_env, only : real64
    use omp_lib, only : omp_set_num_threads, omp_set_dynamic, omp_set_max_active_levels
    use linalg_sparse_kernels, only : triangular_schedule, msr_schedule_arrays, msr_lu_solve_scheduled
    implicit none
    integer :: width, n, i, p, threads
    character(len=16) :: test_case
    integer, allocatable :: indices(:), ju(:)
    real(real64), allocatable :: values(:), rhs(:), expected(:), sol(:), ux(:)
    type(triangular_schedule) :: sched

    if (command_argument_count() > 0) then
        call get_command_argument(1, test_case)
        if (test_case /= 'negative') error stop 'Unknown test case'
        call msr_schedule_arrays(0, [0], [integer ::], sched, min_parallel_work=-1)
        stop 0
    end if
    call omp_set_dynamic(.false.)
    do width = 255, 257
        n = 2*width
        allocate(indices(n+1+n), ju(n), values(n+1+n), rhs(n), expected(n), sol(n), ux(n))
        values = 0.0d0
        values(:n) = 0.5d0
        p = n+2
        do i = 1, n
            indices(i) = p
            if (i <= width) then
                ju(i) = p
                indices(p) = i+width
                values(p) = 0.25d0
            else
                indices(p) = i-width
                values(p) = 0.5d0
                ju(i) = p+1
            end if
            p = p+1
        end do
        indices(n+1) = p
        expected = [(1.0d0 + real(i, real64)/real(n, real64), i=1,n)]
        ux(:width) = 2.0d0*expected(:width) + 0.25d0*expected(width+1:)
        ux(width+1:) = 2.0d0*expected(width+1:)
        rhs(:width) = ux(:width)
        rhs(width+1:) = ux(width+1:) + 0.5d0*ux(:width)
        call msr_schedule_arrays(n, indices, ju, sched)
        if (size(sched%fwd_ptr) /= 3 .or. size(sched%bwd_ptr) /= 3) error stop 'Bad level count'
        if (any(sched%fwd_ptr(2:3)-sched%fwd_ptr(:2) /= width)) error stop 'Bad forward levels'
        if (any(sched%bwd_ptr(2:3)-sched%bwd_ptr(:2) /= width)) error stop 'Bad backward levels'
        if (any(sched%fwd_parallel) .or. any(sched%bwd_parallel)) error stop 'Sparse level incorrectly eligible'
        do threads = 1, 2
            call omp_set_num_threads(threads)
            call msr_lu_solve_scheduled(n, rhs, sol, values, indices, ju, sched)
            if (maxval(abs(sol-expected)) > 1.0d-12) error stop 'Triangular solve mismatch'
        end do
        call msr_schedule_arrays(n, indices, ju, sched, min_parallel_work=0)
        if (any(sched%fwd_parallel .neqv. (width >= 256))) error stop 'Bad zero forward threshold'
        if (any(sched%bwd_parallel .neqv. (width >= 256))) error stop 'Bad zero backward threshold'
        call msr_lu_solve_scheduled(n, rhs, sol, values, indices, ju, sched)
        if (maxval(abs(sol-expected)) > 1.0d-12) error stop 'Custom threshold solve mismatch'
        call msr_schedule_arrays(n, indices, ju, sched, min_parallel_work=huge(0))
        if (any(sched%fwd_parallel) .or. any(sched%bwd_parallel)) error stop 'Bad maximum threshold'
        if (width == 256) then
            call msr_schedule_arrays(n, indices, ju, sched, min_parallel_work=17*width)
            if (sched%fwd_parallel(1) .or. .not.sched%fwd_parallel(2)) error stop 'Bad forward threshold boundary'
            if (sched%bwd_parallel(1) .or. .not.sched%bwd_parallel(2)) error stop 'Bad backward threshold boundary'
            call msr_schedule_arrays(n, indices, ju, sched, min_parallel_work=17*width+1)
            if (any(sched%fwd_parallel) .or. any(sched%bwd_parallel)) error stop 'Bad threshold boundary plus one'
        end if
        deallocate(indices, ju, values, rhs, expected, sol, ux)
    end do
    call test_work_threshold()
    call test_diagonal_work()

contains

    subroutine test_work_threshold()
        integer, parameter :: w = 256, order = 2*w, degree = 64
        integer :: missing, row, col, pos, count, thread_count, active_levels
        integer, allocatable :: ind(:), upper(:)
        real(real64), allocatable :: val(:), x(:), y(:), b(:), result(:)
        type(triangular_schedule) :: built, manual

        do missing = 16, 17
            count = 2*w*degree - 2*missing
            allocate(ind(order+1+count), upper(order), val(order+1+count), &
                x(order), y(order), b(order), result(order))
            val = 0.001d0
            val(:order) = 1.0d0
            pos = order+2
            do row = 1, order
                ind(row) = pos
                if (row > w) then
                    do col = 1, degree
                        if (row > order-missing .and. col == degree) cycle
                        ind(pos) = col
                        pos = pos + 1
                    end do
                end if
                upper(row) = pos
                if (row <= w) then
                    do col = 1, degree
                        if (row > w-missing .and. col == degree) cycle
                        ind(pos) = w+col
                        pos = pos + 1
                    end do
                end if
            end do
            ind(order+1) = pos
            x = [(1.0d0 + real(row, real64)/real(order, real64), row=1,order)]
            do row = 1, order
                y(row) = x(row)
                do col = upper(row), ind(row+1)-1
                    y(row) = y(row) + val(col)*x(ind(col))
                end do
            end do
            do row = 1, order
                b(row) = y(row)
                do col = ind(row), upper(row)-1
                    b(row) = b(row) + val(col)*y(ind(col))
                end do
            end do
            call msr_schedule_arrays(order, ind, upper, built)
            if (size(built%fwd_parallel) /= 2 .or. size(built%bwd_parallel) /= 2) error stop 'Bad work levels'
            if (built%fwd_parallel(1) .or. built%bwd_parallel(1)) error stop 'Empty levels incorrectly eligible'
            if (built%fwd_parallel(2) .neqv. (missing == 16)) error stop 'Bad forward work threshold'
            if (built%bwd_parallel(2) .neqv. (missing == 16)) error stop 'Bad backward work threshold'
            manual%fwd_ptr = built%fwd_ptr
            manual%fwd_rows = built%fwd_rows
            manual%bwd_ptr = built%bwd_ptr
            manual%bwd_rows = built%bwd_rows
            manual%min_parallel_work = 0
            do thread_count = 1, 2
                call omp_set_num_threads(thread_count)
                call msr_lu_solve_scheduled(order, b, result, val, ind, upper, built)
                if (maxval(abs(result-x)) > 1.0d-12) error stop 'Work-gated solve mismatch'
                call msr_lu_solve_scheduled(order, b, result, val, ind, upper, manual)
                if (maxval(abs(result-x)) > 1.0d-12) error stop 'Manual schedule solve mismatch'
            end do
            allocate(manual%fwd_parallel(1), manual%bwd_parallel(1), source=.false.)
            call msr_lu_solve_scheduled(order, b, result, val, ind, upper, manual)
            if (maxval(abs(result-x)) > 1.0d-12) error stop 'Incomplete metadata solve mismatch'
            deallocate(manual%fwd_parallel, manual%bwd_parallel)
            do active_levels = 1, 2
                call omp_set_max_active_levels(active_levels)
                !$omp parallel default(shared)
                !$omp single
                call msr_lu_solve_scheduled(order, b, result, val, ind, upper, built)
                !$omp end single
                !$omp end parallel
                if (maxval(abs(result-x)) > 1.0d-12) error stop 'Nested solve mismatch'
            end do
            deallocate(ind, upper, val, x, y, b, result)
        end do
    end subroutine

    subroutine test_diagonal_work()
        integer :: order
        integer, allocatable :: ind(:), upper(:)
        real(real64), allocatable :: val(:), b(:), result(:)
        type(triangular_schedule) :: diagonal

        do order = 262143, 262144
            allocate(ind(order+1), upper(order), val(order+1), b(order), result(order))
            ind = order+2
            upper = order+2
            val = 1.0d0
            b = 2.0d0
            call msr_schedule_arrays(order, ind, upper, diagonal)
            if (diagonal%fwd_parallel(1) .neqv. (order == 262144)) error stop 'Bad diagonal forward work'
            if (diagonal%bwd_parallel(1) .neqv. (order == 262144)) error stop 'Bad diagonal backward work'
            call msr_lu_solve_scheduled(order, b, result, val, ind, upper, diagonal)
            if (any(result /= b)) error stop 'Diagonal solve mismatch'
            deallocate(ind, upper, val, b, result)
        end do
    end subroutine
end program
