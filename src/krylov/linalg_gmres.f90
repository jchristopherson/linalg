module linalg_gmres
    !! Native restarted GMRES with right preconditioning. All Krylov state is
    !! call-local, so independent solves do not share mutable data. The solver
    !! applies only the operators it is given and never forms the matrix.
    use iso_fortran_env, only : int32, int64, real64
    use ieee_arithmetic, only : ieee_is_finite
    use omp_lib, only : omp_get_max_threads
    use linalg_errors
    use linalg_linear_operators, only : linear_operator
    implicit none
    private
    public :: gmres_restarted
    integer, parameter :: omp_min_length = 4096
        !! Vectors shorter than this are reduced serially, since a thread team
        !! would cost more than the arithmetic it divides.

contains

! ------------------------------------------------------------------------------
subroutine gmres_restarted(a, b, x, target, restart, budget, guess, pre, &
    matvecs, pre_applies, backend_status, status)
    !! Runs restarted GMRES on A*X=B. When GUESS is true, X holds the initial
    !! guess on entry; otherwise the zero vector is used and no product is
    !! needed for the first residual. Convergence means NORM2(B-A*X) <= TARGET.
    !! The residual is recomputed from the operator at each restart, so the
    !! stopping test never relies only on the Arnoldi estimate.
    class(linear_operator), intent(in) :: a
        !! Square operator, applied only through APPLY.
    real(real64), intent(in) :: b(:)
        !! Right-hand side with N elements.
    real(real64), intent(inout) :: x(:)
        !! Initial guess on entry and latest iterate on exit.
    real(real64), intent(in) :: target
        !! Nonnegative absolute residual bound.
    integer, intent(in) :: restart
        !! Krylov dimension per cycle, at least one.
    integer, intent(in) :: budget
        !! Maximum number of operator applications, at least one.
    logical, intent(in) :: guess
        !! True when X contains an initial guess that must be multiplied.
    class(linear_operator), intent(in), optional :: pre
        !! Fixed right preconditioner that applies M**(-1).
    integer, intent(inout) :: matvecs
        !! Operator applications performed, incremented here.
    integer, intent(inout) :: pre_applies
        !! Preconditioner applications performed, incremented here.
    integer, intent(out) :: backend_status
        !! Zero normally, or -1 when the operator budget stopped the solve.
    integer, intent(out) :: status
        !! LA_NO_ERROR on convergence; LA_CONVERGENCE_ERROR for budget,
        !! breakdown, or stagnation; LA_INVALID_OPERATION_ERROR for nonfinite
        !! callback output; LA_OUT_OF_MEMORY_ERROR for workspace overflow or
        !! allocation failure.

    integer :: n, i, j, m, k, ierr
    integer(int64) :: basis, index_limit
    logical :: lucky, stalled
    real(real64) :: rnorm, prev_norm, temp
    real(real64), allocatable :: v(:,:), z(:,:), h(:,:), cs(:), sn(:)
    real(real64), allocatable :: g(:), r(:), w(:), y(:)

    status = LA_NO_ERROR
    backend_status = 0
    n = size(b)
    basis = int(restart, int64)
    index_limit = int(huge(0_int32), int64)
    if (basis + 1 > index_limit .or. &
        int(n, int64) * (basis + 1) > index_limit .or. &
        basis * (basis + 1) > index_limit) then
        status = LA_OUT_OF_MEMORY_ERROR
        return
    end if
    allocate(v(n, restart+1), z(n, restart), h(restart+1, restart), &
        cs(restart), sn(restart), g(restart+1), r(n), w(n), y(restart), &
        stat = ierr)
    if (ierr /= 0) then
        status = LA_OUT_OF_MEMORY_ERROR
        return
    end if

    ! A zero guess has zero residual without any product
    if (guess) then
        call checked_apply(a, x, r, matvecs, budget, status, backend_status)
        if (status /= LA_NO_ERROR) return
        r = b - r
    else
        r = b
    end if

    prev_norm = huge(0.0d0)
    stalled = .false.
    do
        rnorm = vec_norm2(r)
        if (.not.ieee_is_finite(rnorm)) then
            status = LA_INVALID_OPERATION_ERROR
            return
        end if
        if (rnorm <= target) return

        ! Repeated lucky breakdown without a residual decrease cannot progress
        if (stalled .and. rnorm >= prev_norm) then
            status = LA_CONVERGENCE_ERROR
            return
        end if
        prev_norm = rnorm

        ! Start a cycle from the normalized residual
        v(:,1) = r / rnorm
        g = 0.0d0
        g(1) = rnorm
        m = 0
        lucky = .false.
        do j = 1, restart
            if (present(pre)) then
                call pre%apply(v(:,j), z(:,j))
                pre_applies = pre_applies + 1
                if (.not.all(ieee_is_finite(z(:,j)))) then
                    status = LA_INVALID_OPERATION_ERROR
                    exit
                end if
            else
                z(:,j) = v(:,j)
            end if
            call checked_apply(a, z(:,j), w, matvecs, budget, status, &
                backend_status)
            if (status /= LA_NO_ERROR) exit

            ! Modified Gram-Schmidt orthogonalization against the basis
            do i = 1, j
                h(i,j) = vec_dot(w, v(:,i))
                w = w - h(i,j) * v(:,i)
            end do
            h(j+1,j) = vec_norm2(w)
            lucky = h(j+1,j) == 0.0d0
            if (.not.lucky) v(:,j+1) = w / h(j+1,j)

            ! Apply the earlier rotations, then create the new one
            do i = 1, j-1
                temp = cs(i)*h(i,j) + sn(i)*h(i+1,j)
                h(i+1,j) = -sn(i)*h(i,j) + cs(i)*h(i+1,j)
                h(i,j) = temp
            end do
            call givens(h(j,j), h(j+1,j), cs(j), sn(j))
            h(j,j) = cs(j)*h(j,j) + sn(j)*h(j+1,j)
            h(j+1,j) = 0.0d0
            g(j+1) = -sn(j)*g(j)
            g(j) = cs(j)*g(j)
            m = j
            if (abs(g(j+1)) <= target .or. lucky) exit
        end do

        ! Update the iterate with the m completed Arnoldi steps
        if (m > 0 .and. status /= LA_INVALID_OPERATION_ERROR) then
            do i = m, 1, -1
                temp = g(i)
                do k = i+1, m
                    temp = temp - h(i,k) * y(k)
                end do
                if (h(i,i) == 0.0d0) then
                    status = LA_CONVERGENCE_ERROR
                    exit
                end if
                y(i) = temp / h(i,i)
            end do
            if (status == LA_NO_ERROR) then
                do i = 1, m
                    x = x + y(i) * z(:,i)
                end do
            end if
        end if
        if (status /= LA_NO_ERROR) return

        stalled = lucky

        ! The true residual decides whether another cycle is needed
        call checked_apply(a, x, r, matvecs, budget, status, backend_status)
        if (status /= LA_NO_ERROR) return
        r = b - r
    end do
end subroutine

! ------------------------------------------------------------------------------
subroutine checked_apply(a, src, dst, matvecs, budget, status, backend_status)
    !! Applies A after checking the operator budget, and rejects nonfinite
    !! output. The budget counts operator applications made by this solve.
    class(linear_operator), intent(in) :: a
        !! Operator to apply.
    real(real64), intent(in) :: src(:)
        !! Input vector; must not overlap DST.
    real(real64), intent(out) :: dst(:)
        !! Output vector.
    integer, intent(inout) :: matvecs
        !! Applications performed so far, incremented on success.
    integer, intent(in) :: budget
        !! Maximum number of applications.
    integer, intent(out) :: status
        !! Library status for this application.
    integer, intent(inout) :: backend_status
        !! Set to -1 when the budget is exhausted.

    status = LA_NO_ERROR
    if (matvecs >= budget) then
        backend_status = -1
        status = LA_CONVERGENCE_ERROR
        return
    end if
    call a%apply(src, dst)
    matvecs = matvecs + 1
    if (.not.all(ieee_is_finite(dst))) status = LA_INVALID_OPERATION_ERROR
end subroutine

! ------------------------------------------------------------------------------
function vec_dot(x, y) result(rst)
    !! Computes the dot product of two equal-length vectors. Long vectors are
    !! summed in parallel; each thread's partial sum is combined by reduction.
    real(real64), intent(in) :: x(:)
        !! First vector.
    real(real64), intent(in) :: y(:)
        !! Second vector, the same length as X.
    real(real64) :: rst
        !! The dot product.
    integer :: i
    rst = 0.0d0
    if (size(x) >= omp_min_length .and. omp_get_max_threads() > 1) then
        !$omp parallel do default(shared) private(i) reduction(+:rst) schedule(static)
        do i = 1, size(x)
            rst = rst + x(i) * y(i)
        end do
        !$omp end parallel do
    else
        do i = 1, size(x)
            rst = rst + x(i) * y(i)
        end do
    end if
end function

! ------------------------------------------------------------------------------
function vec_norm2(x) result(rst)
    !! Computes the Euclidean norm with a scaled sum of squares, so the squares
    !! cannot overflow or underflow for large or small entries. The maximum
    !! magnitude is found first, then the scaled squares are summed in parallel.
    real(real64), intent(in) :: x(:)
        !! The vector.
    real(real64) :: rst
        !! The Euclidean norm of X.
    real(real64) :: scl, acc
    integer :: i
    logical :: use_parallel
    use_parallel = size(x) >= omp_min_length .and. omp_get_max_threads() > 1
    scl = 0.0d0
    if (use_parallel) then
        !$omp parallel do default(shared) private(i) reduction(max:scl) schedule(static)
        do i = 1, size(x)
            scl = max(scl, abs(x(i)))
        end do
        !$omp end parallel do
    else
        do i = 1, size(x)
            scl = max(scl, abs(x(i)))
        end do
    end if
    if (scl == 0.0d0 .or. .not.ieee_is_finite(scl)) then
        rst = scl
        return
    end if
    acc = 0.0d0
    if (use_parallel) then
        !$omp parallel do default(shared) private(i) reduction(+:acc) schedule(static)
        do i = 1, size(x)
            acc = acc + (x(i) / scl)**2
        end do
        !$omp end parallel do
    else
        do i = 1, size(x)
            acc = acc + (x(i) / scl)**2
        end do
    end if
    rst = scl * sqrt(acc)
end function

! ------------------------------------------------------------------------------
pure subroutine givens(a, b, c, s)
    !! Computes a plane rotation such that C*A+S*B is the new leading entry
    !! and -S*A+C*B is zero. The formulas avoid overflow in the squares.
    real(real64), intent(in) :: a
        !! Leading entry of the pair.
    real(real64), intent(in) :: b
        !! Entry to annihilate.
    real(real64), intent(out) :: c
        !! Cosine of the rotation.
    real(real64), intent(out) :: s
        !! Sine of the rotation.

    real(real64) :: t

    if (b == 0.0d0) then
        c = 1.0d0
        s = 0.0d0
    else if (abs(b) > abs(a)) then
        t = a / b
        s = 1.0d0 / sqrt(1.0d0 + t*t)
        c = s * t
    else
        t = b / a
        c = 1.0d0 / sqrt(1.0d0 + t*t)
        s = c * t
    end if
end subroutine

end module
