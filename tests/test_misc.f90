! test_misc.f90
! SPDX-License-Identifier: MIT

! Tests miscellaneous routines.
module test_misc
    use, intrinsic :: iso_fortran_env, only : real64
    use linalg
    use test_core
    use fortran_test_helper
    implicit none
contains
! ******************************************************************************
! DIAGONAL MATRIX MULTIPLICATION TEST
! ------------------------------------------------------------------------------
    function test_diagonal_mtx_mult() result(rst)
        ! Parameters
        integer, parameter :: m = 30
        integer, parameter :: n = 30
        integer, parameter :: k = 30
        real(real64), parameter :: alpha = 1.0d0
        real(real64), parameter :: beta = 0.25d0

        ! Local Variables
        integer :: i
        real(real64), dimension(m, n) :: c1, ans1
        real(real64), dimension(k, n) :: b1, b2, ans2
        real(real64), dimension(m, k) :: d1
        real(real64), dimension(k) :: d1v
        logical :: rst

        ! Initialization
        rst = .true.
        call create_random_array(c1)
        call create_random_array(b1)
        call create_random_array(d1v)
        d1 = 0.0d0
        do i = 1, k
            d1(i,i) = d1v(i)
        end do

        ! Compute C1 = D1 * B1 + C1
        ans1 = alpha * matmul(d1, b1) + beta * c1
        call diag_mtx_mult(.true., .false., alpha, d1v, b1, beta, c1)

        ! Test
        if (.not.assert(ans1, c1, tol = REAL64_TOL)) then
            rst = .false.
            print '(A)', "Test Failed: Diagonal Matrix Multiply Test 1"
        end if

        ! Compute C1 = D1 * B1**T + C1
        ans1 = alpha * matmul(d1, transpose(b1)) + beta * c1
        call diag_mtx_mult(.true., .true., alpha, d1v, b1, beta, c1)

        ! Test
        if (.not.assert(ans1, c1, tol = REAL64_TOL)) then
            rst = .false.
            print '(A)', "Test Failed: Diagonal Matrix Multiply Test 2"
        end if

        ! Compute B2 = D1 * B2
        ans2 = alpha * matmul(d1, b2)
        call diag_mtx_mult(.true., alpha, d1v, b2)

        ! Test
        if (.not.assert(ans2, b2, tol = REAL64_TOL)) then
            rst = .false.
            print '(A)', "Test Failed: Diagonal Matrix Multiply Test 3"
        end if
    end function

! ------------------------------------------------------------------------------
    function test_diagonal_mtx_mult_cmplx() result(rst)
        ! Parameters
        integer, parameter :: m = 30
        integer, parameter :: n = 30
        integer, parameter :: k = 30
        complex(real64), parameter :: alpha = (1.0d0, 0.0d0)
        complex(real64), parameter :: beta = (0.25d0, 0.0d0)

        ! Local Variables
        integer :: i
        complex(real64), dimension(m, n) :: c1, ans1
        complex(real64), dimension(k, n) :: b1, b2, ans2
        complex(real64), dimension(m, k) :: d1
        complex(real64), dimension(k) :: d1v
        logical :: rst

        ! Initialization
        rst = .true.
        call create_random_array(c1)
        call create_random_array(b1)
        call create_random_array(d1v)
        d1 = 0.0d0
        do i = 1, k
            d1(i,i) = d1v(i)
        end do

        ! Compute C1 = D1 * B1 + C1
        ans1 = alpha * matmul(d1, b1) + beta * c1
        call diag_mtx_mult(.true., LA_NO_OPERATION, alpha, d1v, b1, beta, c1)

        ! Test
        if (.not.assert(ans1, c1, tol = REAL64_TOL)) then
            rst = .false.
            print '(A)', "Test Failed: Complex Diagonal Matrix Multiply Test 1"
        end if

        ! Compute C1 = D1 * B1**T + C1
        ans1 = alpha * matmul(d1, transpose(b1)) + beta * c1
        call diag_mtx_mult(.true., LA_TRANSPOSE, alpha, d1v, b1, beta, c1)

        ! Test
        if (.not.assert(ans1, c1, tol = REAL64_TOL)) then
            rst = .false.
            print '(A)', "Test Failed: Complex Diagonal Matrix Multiply Test 2"
        end if

        ! Compute B2 = D1 * B2
        ans2 = alpha * matmul(d1, b2)
        call diag_mtx_mult(.true., alpha, d1v, b2)

        ! Test
        if (.not.assert(ans2, b2, tol = REAL64_TOL)) then
            rst = .false.
            print '(A)', "Test Failed: Complex Diagonal Matrix Multiply Test 3"
        end if
    end function

! ******************************************************************************
! RANK 1 UPDATE TEST
! ------------------------------------------------------------------------------
    function test_rank1_update() result(rst)
        ! Parameters
        integer, parameter :: m = 50
        integer, parameter :: n = 20
        real(real64), parameter :: alpha = 0.5d0

        ! Local Variables
        real(real64), dimension(m, n) :: a, a1, b
        real(real64), dimension(m, 1) :: x
        real(real64), dimension(n, 1) :: y
        logical :: rst

        ! Initialization
        call create_random_array(a)
        call create_random_array(x)
        call create_random_array(y)
        a1 = a

        ! Define the solution
        b = alpha * matmul(x, transpose(y)) + a

        ! Perform the operation
        call rank1_update(alpha, x(:,1), y(:,1), a1)

        ! Compare the results
        if (.not.assert(a1, b, tol = REAL64_TOL)) then
            print '(A)', "Test Failed: Rank 1 Update"
            rst = .false.
        else
            rst = .true.
        end if
    end function

! ------------------------------------------------------------------------------
    function test_rank1_update_cmplx() result(rst)
        ! Parameters
        integer, parameter :: m = 50
        integer, parameter :: n = 20
        complex(real64), parameter :: alpha = (0.5d0, 0.0d0)

        ! Local Variables
        complex(real64), dimension(m, n) :: a, a1, b
        complex(real64), dimension(m, 1) :: x
        complex(real64), dimension(n, 1) :: y
        logical :: rst

        ! Initialization
        call create_random_array(a)
        call create_random_array(x)
        call create_random_array(y)
        a1 = a

        ! Define the solution
        b = alpha * matmul(x, conjg(transpose(y))) + a

        ! Perform the operation
        call rank1_update(alpha, x(:,1), y(:,1), a1)

        ! Compare the results
        if (.not.assert(a1, b, tol = REAL64_TOL)) then
            print '(A)', "Test Failed: Rank 1 Update"
            rst = .false.
        else
            rst = .true.
        end if
    end function

! ******************************************************************************
! MATRIX RANK TESTS
! ------------------------------------------------------------------------------
    ! REF: http://www.mathworks.com/help/matlab/ref/pinv.html?s_tid=srchtitle
    function test_rank() result(rst)
        ! Local Variables
        real(real64), dimension(8, 6) :: a
        logical :: rst

        ! Initialization
        a = reshape([64, 9, 17, 40, 32, 41, 49, 8, 2, 55, 47, 26, 34, 23, 15, &
            58, 3, 54, 46, 27, 35, 22, 14, 59, 61, 12, 20, 37, 29, 44, 52, 5, &
            60, 13, 21, 36, 28, 45, 53, 4, 6, 51, 43, 30, 38, 19, 11, 62], &
            [8, 6])

        ! The rank of A should be 3
        if (mtx_rank(a) /= 3) then
            print '(A)', "Test Failed: Matrix Rank"
            rst = .false.
        else
            rst = .true.
        end if
    end function

! ******************************************************************************
! TRIANGULAR MATRIX MULTIPLICATION TESTS
! ------------------------------------------------------------------------------
    function test_tri_mtx_mult_1() result(rst)
        ! Parameters
        integer, parameter :: n = 100
        real(real64), parameter :: alpha = 1.5d0
        real(real64), parameter :: beta = -3.0d0

        ! Local Variables
        logical :: check, rst
        integer :: j
        real(real64) :: a(n,n), b(n,n), bans(n,n)

        ! Initialization
        check = .true.
        call create_random_array(a)
        do j = 1, n
            a(j+1:n,j) = 0.0d0
        end do

        ! Test 1 (beta = 0)
        call tri_mtx_mult(.true., alpha, a, 0.0d0, b)
        bans = alpha * matmul(transpose(a), a)
        if (.not.assert(b, bans, tol = REAL64_TOL)) then
            check = .false.
            print '(A)', "Test Failed: Triangular Matrix Update - Test 1A"
        end if
        rst = check
        
        ! Test 2 (beta /= 0)
        check = .true.
        call tri_mtx_mult(.true., alpha, a, beta, b)
        bans = alpha * matmul(transpose(a), a) + beta * bans
        if (.not.assert(b, bans, tol = REAL64_TOL)) then
            check = .false.
            rst = .false.
            print '(A)', "Test Failed: Triangular Matrix Update - Test 1B"
        end if
    end function

! ------------------------------------------------------------------------------
    function test_tri_mtx_mult_1_cmplx() result(rst)
        ! Parameters
        integer, parameter :: n = 100
        complex(real64), parameter :: alpha = (1.5d0, 0.0d0)
        complex(real64), parameter :: beta = (-3.0d0, 0.0d0)

        ! Local Variables
        logical :: check, rst
        integer :: j
        complex(real64) :: a(n,n), b(n,n), bans(n,n)

        ! Initialization
        check = .true.
        call create_random_array(a)
        do j = 1, n
            a(j+1:n,j) = (0.0d0, 0.0d0)
        end do

        ! Test 1 (beta = 0)
        call tri_mtx_mult(.true., alpha, a, (0.0d0, 0.0d0), b)
        bans = alpha * matmul(transpose(a), a)
        if (.not.assert(b, bans, tol = REAL64_TOL)) then
            check = .false.
            print '(A)', "Test Failed: Complex Triangular Matrix Update - Test 1A"
        end if
        rst = check
        
        ! Test 2 (beta /= 0)
        check = .true.
        call tri_mtx_mult(.true., alpha, a, beta, b)
        bans = alpha * matmul(transpose(a), a) + beta * bans
        if (.not.assert(b, bans, tol = REAL64_TOL)) then
            check = .false.
            rst = .false.
            print '(A)', "Test Failed: Complex Triangular Matrix Update - Test 1B"
        end if
    end function

! ------------------------------------------------------------------------------
    function test_tri_mtx_mult_2() result(rst)
        ! Parameters
        integer, parameter :: n = 100
        real(real64), parameter :: alpha = 1.5d0
        real(real64), parameter :: beta = -3.0d0

        ! Local Variables
        logical :: check, rst
        integer :: j
        real(real64) :: a(n,n), b(n,n), bans(n,n)

        ! Initialization
        check = .true.
        call create_random_array(a)
        do j = 2, n
            a(1:j-1,j) = 0.0d0
        end do

        ! Test 1 (beta = 0)
        call tri_mtx_mult(.false., alpha, a, 0.0d0, b)
        bans = alpha * matmul(a, transpose(a))
        if (.not.assert(b, bans, tol = REAL64_TOL)) then
            check = .false.
            print '(A)', "Test Failed: Triangular Matrix Update - Test 2A"
        end if
        rst = check
        
        ! Test 2 (beta /= 0)
        check = .true.
        call tri_mtx_mult(.false., alpha, a, beta, b)
        bans = alpha * matmul(a, transpose(a)) + beta * bans
        if (.not.assert(b, bans, tol = REAL64_TOL)) then
            check = .false.
            rst = .false.
            print '(A)', "Test Failed: Triangular Matrix Update - Test 2B"
        end if
    end function

! ------------------------------------------------------------------------------
    function test_tri_mtx_mult_2_cmplx() result(rst)
        ! Parameters
        integer, parameter :: n = 100
        complex(real64), parameter :: alpha = (1.5d0, 0.0d0)
        complex(real64), parameter :: beta = (-3.0d0, 0.0d0)

        ! Local Variables
        logical :: check, rst
        integer :: j
        complex(real64) :: a(n,n), b(n,n), bans(n,n)

        ! Initialization
        check = .true.
        call create_random_array(a)
        do j = 2, n
            a(1:j-1,j) = (0.0d0, 0.0d0)
        end do

        ! Test 1 (beta = 0)
        call tri_mtx_mult(.false., alpha, a, (0.0d0, 0.0d0), b)
        bans = alpha * matmul(a, transpose(a))
        if (.not.assert(b, bans, tol = REAL64_TOL)) then
            check = .false.
            print '(A)', "Test Failed: Complex Triangular Matrix Update - Test 2A"
        end if
        rst = check
        
        ! Test 2 (beta /= 0)
        check = .true.
        call tri_mtx_mult(.false., alpha, a, beta, b)
        bans = alpha * matmul(a, transpose(a)) + beta * bans
        if (.not.assert(b, bans, tol = REAL64_TOL)) then
            check = .false.
            rst = .false.
            print '(A)', "Test Failed: Complex Triangular Matrix Update - Test 2B"
        end if
    end function

! ******************************************************************************
! TEST MATRIX MULTIPLICATION
! ------------------------------------------------------------------------------
    !
    function test_mtx_mult_1() result(rst)
        ! Arguments
        logical :: rst

        ! Local Variables
        integer, parameter :: m = 50
        integer, parameter :: n = 20
        integer, parameter :: k = 30
        real(real64), parameter :: alpha = 1.0d0
        real(real64), parameter :: beta = 0.0d0
        real(real64) :: a(m, k), b(n, k), c(m, n), ans(m, n)

        ! Initialization
        rst = .true.
        call create_random_array(a)
        call create_random_array(b)
        call create_random_array(c)

        ! Compute the solution
        ans = alpha * matmul(a, transpose(b)) + beta * c

        ! Test
        call mtx_mult(.false., .true., alpha, a, b, beta, c)
        if (.not.assert(c, ans, tol = REAL64_TOL)) then
            rst = .false.
            print '(A)', "Test Failed: Matrix Multiplication - Test 1"
        end if
    end function

! ------------------------------------------------------------------------------
    function test_mtx_mult_1_cmplx() result(rst)
        ! Arguments
        logical :: rst

        ! Local Variables
        integer, parameter :: m = 50
        integer, parameter :: n = 20
        integer, parameter :: k = 30
        complex(real64), parameter :: alpha = (1.0d0, 0.0d0)
        complex(real64), parameter :: beta = (0.0d0, 0.0d0)
        complex(real64) :: a(m, k), b(n, k), c(m, n), ans(m, n)

        ! Initialization
        rst = .true.
        call create_random_array(a)
        call create_random_array(b)
        call create_random_array(c)

        ! Compute the solution
        ans = alpha * matmul(a, conjg(transpose(b))) + beta * c
        ! ans = c
        ! call ZGEMM('N', 'C', m, n, k, alpha, a, m, b, n, beta, ans, m)

        ! Test
        call mtx_mult(LA_NO_OPERATION, LA_HERMITIAN_TRANSPOSE, alpha, a, b, &
            beta, c)
        if (.not.assert(c, ans, tol = REAL64_TOL)) then
            rst = .false.
            print '(A)', "Test Failed: Complex Matrix Multiplication - Test 1"
        end if
    end function

! ******************************************************************************
! TEST TRIANGULAR SYSTEM SOLUTIONS
! ------------------------------------------------------------------------------
    function test_tri_mtx_solve_1() result(rst)
        ! Arguments
        logical :: rst

        ! Local Variables
        integer, parameter :: n = 200
        integer, parameter :: nrhs = 20
        real(real64), parameter :: alpha = 1.0d0
        integer :: i, j
        real(real64) :: a(n,n), b1(n,nrhs), x1(n,nrhs), check1(n,nrhs), expected(n,nrhs)

        ! Initialization - upper triangular systems
        rst = .true.
        a = 0.0d0
        do j = 1, n
            a(j,j) = 2.0d0
            do i = 1, j - 1
                a(i,j) = real(mod(i + 2*j, 7) - 3, real64) / 1000.0d0
            end do
        end do
        do j = 1, nrhs
            do i = 1, n
                expected(i,j) = real(mod(i + j, 11) - 5, real64) / 5.0d0
            end do
        end do
        b1 = matmul(a, expected)

        ! Compute the solution to A * X1 = B1
        x1 = solve_triangular_system(.true., .true., .false., .true., &
            alpha, a, b1)

        ! Verify that A * X1 = B1
        check1 = matmul(a, x1)
        if (.not.all(abs(x1 - expected) < REAL64_TOL) .or. &
            .not.all(abs(b1 - check1) < REAL64_TOL)) then
            rst = .false.
            print '(A)', "Test Failed: Tri Matrix Solve - Test 1A"
        end if
    end function

! ------------------------------------------------------------------------------
    function test_tri_mtx_solve_1_cmplx() result(rst)
        ! Arguments
        logical :: rst

        ! Local Variables
        integer, parameter :: n = 200
        integer, parameter :: nrhs = 20
        complex(real64), parameter :: alpha = (1.0d0, 0.0d0)
        integer :: i, j
        complex(real64) :: a(n,n), b1(n,nrhs), x1(n,nrhs), check1(n,nrhs), expected(n,nrhs)

        ! Initialization - upper triangular systems
        rst = .true.
        a = (0.0d0, 0.0d0)
        do j = 1, n
            a(j,j) = (2.0d0, 0.5d0)
            do i = 1, j - 1
                a(i,j) = cmplx(real(mod(i + 2*j, 7) - 3, real64), &
                    real(mod(2*i + j, 7) - 3, real64), real64) / 1000.0d0
            end do
        end do
        do j = 1, nrhs
            do i = 1, n
                expected(i,j) = cmplx(real(mod(i + j, 11) - 5, real64), &
                    real(mod(i + 2*j, 11) - 5, real64), real64) / 5.0d0
            end do
        end do
        b1 = matmul(a, expected)

        ! Compute the solution to A * X1 = B1
        x1 = solve_triangular_system(.true., .true., .false., .true., &
            alpha, a, b1)

        ! Verify that A * X1 = B1
        check1 = matmul(a, x1)
        if (.not.all(abs(x1 - expected) < REAL64_TOL) .or. &
            .not.all(abs(b1 - check1) < REAL64_TOL)) then
            rst = .false.
            print '(A)', "Test Failed: Complex Tri Matrix Solve - Test 1A"
        end if
    end function
    
! ------------------------------------------------------------------------------
    function test_banded_mtx_mult_dbl() result(rst)
        ! Arguments
        logical :: rst

        ! Local Variables
        integer, parameter :: kl = 3
        integer, parameter :: ku = 4
        integer, parameter :: mb = kl + ku + 1
        integer, parameter :: m = 52
        integer, parameter :: n = 50
        real(real64) :: alpha, beta, a(mb,n), af(m,n), x1(n), y1(m), ans1(m)
        real(real64) :: x2(m), y2(n), ans2(n)
        
        ! Initialization
        rst = .true.
        call random_number(alpha)
        call random_number(beta)
        call random_number(a)
        call random_number(x1)
        call random_number(y1)
        call random_number(x2)
        call random_number(y2)

        ! Construct a full matrix from the banded matrix to use for checking
        call band_mtx_to_full_mtx(kl, ku, a, af)

        ! Test 1
        ans1 = alpha * matmul(af, x1) + beta * y1
        call band_mtx_mult(.false., kl, ku, alpha, a, x1, beta, y1)
        if (.not.assert(ans1, y1, REAL64_TOL)) then
            rst = .false.
            print "(A)", "Test Failed: test_banded_mtx_mult_dbl -1"
        end if

        ! Test 2
        ans2 = alpha * matmul(transpose(af), x2) + beta * y2
        call band_mtx_mult(.true., kl, ku, alpha, a, x2, beta, y2)
        if (.not.assert(ans2, y2, REAL64_TOL)) then
            rst = .false.
            print "(A)", "Test Failed: test_banded_mtx_mult_dbl -2"
        end if
    end function

! ------------------------------------------------------------------------------
    function test_banded_mtx_mult_cmplx() result(rst)
        ! Arguments
        logical :: rst

        ! Local Variables
        integer, parameter :: kl = 3
        integer, parameter :: ku = 4
        integer, parameter :: mb = kl + ku + 1
        integer, parameter :: m = 52
        integer, parameter :: n = 50
        complex(real64) :: alpha, beta, a(mb,n), af(m,n), x1(n), y1(m), ans1(m)
        complex(real64) :: x2(m), y2(n), ans2(n), ans3(n)
        real(real64) :: ar(mb,n), ai(mb,n), mr(m), mi(m), nr(n), ni(n)

        ! Initialization
        rst = .true.
        call random_number(ar)
        call random_number(ai)
        call random_number(mr)
        call random_number(mi)
        call random_number(nr)
        call random_number(ni)
        alpha = cmplx(ar(1,1), ai(1,1))
        beta = cmplx(ar(1,2), ai(1,2))
        a = cmplx(ar, ai)
        x1 = cmplx(nr, ni)
        y1 = cmplx(mr, mi)
        x2 = cmplx(mr, mi)
        y2 = cmplx(nr, ni)

        ! Construct a full matrix from the banded matrix to use for checking
        call band_mtx_to_full_mtx(kl, ku, a, af)

        ! Test 1
        ans1 = alpha * matmul(af, x1) + beta * y1
        call band_mtx_mult(LA_NO_OPERATION, kl, ku, alpha, a, x1, beta, y1)
        if (.not.assert(ans1, y1, tol = REAL64_TOL)) then
            rst = .false.
            print "(A)", "Test Failed: test_banded_mtx_mult_cmplx -1"
        end if

        ! Test 2
        ans2 = alpha * matmul(transpose(af), x2) + beta * y2
        call band_mtx_mult(LA_TRANSPOSE, kl, ku, alpha, a, x2, beta, y2)
        if (.not.assert(ans2, y2, tol = REAL64_TOL)) then
            rst = .false.
            print "(A)", "Test Failed: test_banded_mtx_mult_cmplx -2"
        end if

        ! Test 3
        ans3 = alpha * matmul(conjg(transpose(af)), x2) + beta * y2
        call band_mtx_mult(LA_HERMITIAN_TRANSPOSE, kl, ku, alpha, a, x2, &
            beta, y2)
        if (.not.assert(ans3, y2, tol = REAL64_TOL)) then
            rst = .false.
            print "(A)", "Test Failed: test_banded_mtx_mult_cmplx -3"
        end if
    end function

! ------------------------------------------------------------------------------
    function test_band_diag_mtx_mult_dbl() result(rst)
        ! Arguments
        logical :: rst

        ! Variables
        integer, parameter :: n = 50
        integer, parameter :: kl = 3
        integer, parameter :: ku = 4
        integer, parameter :: mb = kl + ku + 1
        integer :: i
        real(real64) :: alpha, a(mb,n), af(n, n), d(n), df(n, n), a2(mb, n), &
            ans1(n, n), ans2(n, n), a1f(n, n), a2f(n, n)

        ! Initialization
        rst = .true.
        call random_number(alpha)
        call random_number(a)
        call random_number(d)
        call band_mtx_to_full_mtx(kl, ku, a, af)
        a2 = a
        df = 0.0d0
        do i = 1, n
            df(i,i) = d(i)
        end do

        ! Test 1
        ans1 = alpha * matmul(af, df)
        call band_diag_mtx_mult(.true., n, kl, ku, alpha, a, d)
        call band_mtx_to_full_mtx(kl, ku, a, a1f)
        if (.not.assert(ans1, a1f, tol = REAL64_TOL)) then
            rst = .false.
            print "(A)", "Test Failed: test_band_diag_mtx_mult_dbl -1"
        end if

        ! Test 2
        ans2 = alpha * matmul(df, af)
        call band_diag_mtx_mult(.false., n, kl, ku, alpha, a2, d)
        call band_mtx_to_full_mtx(kl, ku, a2, a2f)
        if (.not.assert(ans2, a2f, tol = REAL64_TOL)) then
            rst = .false.
            print "(A)", "Test Failed: test_band_diag_mtx_mult_dbl -2"
        end if
    end function

! ------------------------------------------------------------------------------
    function test_band_diag_mtx_mult_cmplx() result(rst)
        ! Arguments
        logical :: rst

        ! Variables
        integer, parameter :: n = 50
        integer, parameter :: kl = 3
        integer, parameter :: ku = 4
        integer, parameter :: mb = kl + ku + 1
        integer :: i
        complex(real64) :: alpha, a(mb,n), af(n, n), d(n), df(n, n), &
            a2(mb, n), ans1(n, n), ans2(n, n), a1f(n, n), a2f(n, n)
        real(real64) :: alphar, alphai, ar(mb,n), ai(mb,n), dr(n), di(n)

        ! Initialization
        rst = .true.
        call random_number(alphar)
        call random_number(alphai)
        alpha = cmplx(alphar, alphai)
        call random_number(ar)
        call random_number(ai)
        a = cmplx(ar, ai)
        call random_number(dr)
        call random_number(di)
        d = cmplx(dr, di)
        call band_mtx_to_full_mtx(kl, ku, a, af)
        a2 = a
        df = (0.0d0, 0.0d0)
        do i = 1, n
            df(i,i) = d(i)
        end do

        ! Test 1
        ans1 = alpha * matmul(af, df)
        call band_diag_mtx_mult(.true., n, kl, ku, alpha, a, d)
        call band_mtx_to_full_mtx(kl, ku, a, a1f)
        if (.not.assert(ans1, a1f, tol = REAL64_TOL)) then
            rst = .false.
            print "(A)", "Test Failed: test_band_diag_mtx_mult_cmplx -1"
        end if

        ! Test 2
        ans2 = alpha * matmul(df, af)
        call band_diag_mtx_mult(.false., n, kl, ku, alpha, a2, d)
        call band_mtx_to_full_mtx(kl, ku, a2, a2f)
        if (.not.assert(ans2, a2f, tol = REAL64_TOL)) then
            rst = .false.
            print "(A)", "Test Failed: test_band_diag_mtx_mult_cmplx -2"
        end if
    end function

! ------------------------------------------------------------------------------
    function test_basic_utility_edges() result(rst)
        real(real64) :: a(3,4), expected(3,4), x(2), y(2)
        real(real64) :: pivoted(2,2), tri(3,2), upper_expected(2,2)
        real(real64) :: lower_expected(3,2)
        real(real64), allocatable :: band(:,:), dense(:,:), upper(:,:), lower(:,:)
        complex(real64) :: ac(3,4), cx(2), cy(2), ctri(3,2)
        complex(real64), allocatable :: cband(:,:), cdense(:,:)
        logical :: rst

        rst = .true.
        a = reshape([1.0_real64, 2.0_real64, 0.0_real64, &
            3.0_real64, 4.0_real64, 5.0_real64, &
            0.0_real64, 6.0_real64, 7.0_real64, &
            0.0_real64, 0.0_real64, 8.0_real64], [3,4])
        if (trace(a) /= 12.0_real64) then
            rst = .false.
            print *, "trace real", trace(a)
        end if
        ac = cmplx(a, -a, kind = real64)
        if (trace(ac) /= cmplx(12.0_real64, -12.0_real64, kind = real64)) then
            rst = .false.
            print *, "trace complex", trace(ac)
        end if

        pivoted = reshape([0.0_real64, 2.0_real64, 1.0_real64, 3.0_real64], [2,2])
        if (det(pivoted) /= -2.0_real64) then
            rst = .false.
            print *, "det real"
        end if
        if (det(cmplx(pivoted, 0.0_real64, kind = real64)) /= &
            cmplx(-2.0_real64, 0.0_real64, kind = real64)) then
            rst = .false.
            print *, "det complex"
        end if

        x = [2.0_real64, -4.0_real64]
        y = [7.0_real64, 9.0_real64]
        call swap(x, y)
        if (.not.assert(x, [7.0_real64, 9.0_real64], tol = REAL64_TOL) .or. &
            .not.assert(y, [2.0_real64, -4.0_real64], tol = REAL64_TOL)) then
            rst = .false.
            print *, "swap real"
        end if
        cx = [(1.0_real64, 2.0_real64), (3.0_real64, 4.0_real64)]
        cy = [(5.0_real64, 6.0_real64), (7.0_real64, 8.0_real64)]
        call swap(cx, cy)
        if (.not.assert(cx, [(5.0_real64, 6.0_real64), (7.0_real64, 8.0_real64)], &
            tol = REAL64_TOL) .or. .not.assert(cy, &
            [(1.0_real64, 2.0_real64), (3.0_real64, 4.0_real64)], &
            tol = REAL64_TOL)) then
            rst = .false.
            print *, "swap complex"
        end if

        x = [4.0_real64, -8.0_real64]
        call recip_mult_array(4.0_real64, x)
        if (.not.assert(x, [1.0_real64, -2.0_real64], tol = REAL64_TOL)) then
            rst = .false.
            print *, "recip mult"
        end if

        band = dense_to_banded(a, 1, 1)
        dense = banded_to_dense(3, 1, 1, band)
        if (.not.assert(dense, a, tol = REAL64_TOL)) then
            rst = .false.
            print *, "band real"
        end if
        ac = cmplx(a, -a, kind = real64)
        cband = dense_to_banded(ac, 1, 1)
        cdense = banded_to_dense(3, 1, 1, cband)
        if (.not.assert(cdense, ac, tol = REAL64_TOL)) then
            rst = .false.
            print *, "band complex"
        end if

        tri = reshape([1.0_real64, 2.0_real64, 3.0_real64, &
            4.0_real64, 5.0_real64, 6.0_real64], [3,2])
        upper_expected = reshape([1.0_real64, 0.0_real64, &
            4.0_real64, 5.0_real64], [2,2])
        lower_expected = reshape([1.0_real64, 2.0_real64, 3.0_real64, &
            0.0_real64, 5.0_real64, 6.0_real64], [3,2])
        upper = extract_upper_triangular(tri)
        lower = extract_lower_triangular(tri)
        if (.not.assert(upper, upper_expected, tol = REAL64_TOL) .or. &
            .not.assert(lower, lower_expected, tol = REAL64_TOL)) then
            rst = .false.
            print *, "tri real"
        end if
        ctri = cmplx(tri, -tri, kind = real64)
        if (.not.assert(extract_upper_triangular(ctri), &
            cmplx(upper_expected, -upper_expected, kind = real64), tol = REAL64_TOL) .or. &
            .not.assert(extract_lower_triangular(ctri), &
            cmplx(lower_expected, -lower_expected, kind = real64), tol = REAL64_TOL)) then
            rst = .false.
            print *, "tri complex"
        end if

        if (.not.rst) print '(A)', "Test Failed: Basic Utility Edge Cases"
    end function

! ------------------------------------------------------------------------------
end module
