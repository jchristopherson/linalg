! linalg_sparse_benchmark.f90
! SPDX-License-Identifier: MIT

program linalg_sparse_benchmark
    !! Times ARPACK eigen solves on 2D Laplacians, which exercise the parallel
    !! CSR matvec. Sizes straddle the OpenMP threshold, and each size runs with
    !! one thread and with the maximum thread count. The reported eigenvalue
    !! error checks correctness against the analytic largest eigenvalue.
    use iso_fortran_env, only : real64
    use omp_lib
    use linalg_sparse, only : csr_matrix, create_csr_matrix
    use linalg_eigen, only : eigen
    implicit none

    integer, parameter :: nev = 4
        !! Number of eigenvalues requested from each solve.
    integer, parameter :: nrepeat = 3
        !! Repetitions per configuration; the fastest time is reported.
    integer, parameter :: maxiter = 5000
        !! ARPACK restart limit; the largest grid needs more than the default.
    integer, parameter :: grids(3) = [32, 128, 256]
        !! Grid edge lengths; unknowns are GRID**2, and nnz is about 5*GRID**2.
    real(real64), parameter :: pi = acos(-1.0d0)
        !! Used for the analytic eigenvalue.

    integer :: ig, g, n, m, nt, it, max_threads
        !! Loop indices, grid size, unknown count, stored-entry count,
        !! thread count, repetition, and the maximum thread count.
    integer, allocatable :: rows(:), cols(:)
        !! Coordinate-format indices of the Laplacian.
    real(real64), allocatable :: coef(:)
        !! Coordinate-format values of the Laplacian.
    real(real64), allocatable :: vals(:)
        !! Eigenvalues returned by each solve.
    real(real64) :: t0, t1, best, base, exact, err
        !! Timers, fastest time, one-thread baseline, analytic eigenvalue,
        !! and eigenvalue error.
    type(csr_matrix), target :: a
        !! The assembled Laplacian.

    max_threads = omp_get_max_threads()
    write(*, '(a)') 'Symmetric eigen solve on 2D Laplacian (k = 4, largest magnitude)'
    write(*, '(a6, 2a9, a9, a12, a10, a12)') 'grid', 'n', 'nnz', 'threads', &
        'time (s)', 'speedup', 'eig error'

    do ig = 1, size(grids)
        g = grids(ig)
        n = g*g
        allocate(rows(5*n), cols(5*n), coef(5*n))
        call build_laplacian(g, m, rows, cols, coef)
        a = create_csr_matrix(n, n, rows(1:m), cols(1:m), coef(1:m))
        ! The largest eigenvalue of the 5-point stencil with diagonal 4 and
        ! off-diagonals -1 is 4 + 4*cos(pi/(g+1)).
        exact = 4.0d0 + 4.0d0*cos(pi/real(g+1, real64))

        base = 0.0d0
        do nt = 1, max_threads
            if (nt > 1 .and. nt /= max_threads) cycle
            call omp_set_num_threads(nt)
            best = huge(0.0d0)
            do it = 1, nrepeat
                t0 = omp_get_wtime()
                call eigen(a, nev, vals, maxiter = maxiter)
                t1 = omp_get_wtime()
                best = min(best, t1 - t0)
            end do
            if (nt == 1) base = best
            err = abs(maxval(abs(vals)) - exact)
            write(*, '(i6, 2i9, i9, f12.4, f10.2, es12.3)') g, n, m, nt, best, &
                base/best, err
        end do
        deallocate(rows, cols, coef)
    end do

contains

    subroutine build_laplacian(g, m, rows, cols, coef)
        !! Assembles the 5-point Laplacian of a G-by-G grid in coordinate form.
        integer, intent(in) :: g
            !! Grid edge length.
        integer, intent(out) :: m
            !! Number of stored entries written.
        integer, intent(inout) :: rows(:), cols(:)
            !! Coordinate-format row and column indices.
        real(real64), intent(inout) :: coef(:)
            !! Coordinate-format values.
        integer :: i, j, k

        m = 0
        do j = 1, g
            do i = 1, g
                k = (j - 1)*g + i
                call add_entry(m, rows, cols, coef, k, k, 4.0d0)
                if (i > 1) call add_entry(m, rows, cols, coef, k, k - 1, -1.0d0)
                if (i < g) call add_entry(m, rows, cols, coef, k, k + 1, -1.0d0)
                if (j > 1) call add_entry(m, rows, cols, coef, k, k - g, -1.0d0)
                if (j < g) call add_entry(m, rows, cols, coef, k, k + g, -1.0d0)
            end do
        end do
    end subroutine

    subroutine add_entry(m, rows, cols, coef, r, c, v)
        !! Appends one coordinate entry and advances the stored-entry count.
        integer, intent(inout) :: m
            !! Count of entries written so far.
        integer, intent(inout) :: rows(:), cols(:)
            !! Coordinate-format row and column indices.
        real(real64), intent(inout) :: coef(:)
            !! Coordinate-format values.
        integer, intent(in) :: r, c
            !! Row and column of the new entry.
        real(real64), intent(in) :: v
            !! Value of the new entry.
        m = m + 1
        rows(m) = r
        cols(m) = c
        coef(m) = v
    end subroutine

end program
