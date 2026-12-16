! Copyright 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linalg_amg
    !! Smoothed-aggregation AMG for assembled scalar SPD systems. The fixed
    !! V-cycle is an approximate inverse suitable for right-preconditioned
    !! GMRES. Hierarchy construction is CPU-only.
    use iso_fortran_env, only : real64, int64
    use ieee_arithmetic, only : ieee_is_finite
    use omp_lib, only : omp_in_parallel, omp_get_max_threads, &
        omp_get_thread_limit
    use lapack, only : dpotrf, dpotrs
    use linalg_linear_operators, only : linear_operator
    use linalg_sparse, only : csr_matrix, size, matmul, transpose, &
        create_empty_csr_matrix, validate_csr_storage
    use linalg_errors, only : LA_NO_ERROR, LA_MATRIX_NOT_SQUARE_ERROR, &
        LA_CONVERGENCE_ERROR, LA_OUT_OF_MEMORY_ERROR, &
        LA_POSITIVE_DEFINITE_ERROR, LA_INVALID_OPERATION_ERROR
    implicit none
    private
    public :: amg_preconditioner
    public :: amg_setup

    integer, parameter :: max_levels = 20, coarse_limit = 64
        !! Bounds on hierarchy depth and dense coarse factorization order.
    integer, parameter :: parallel_nnz = 50000
        !! Minimum estimated sparse work per requested OpenMP thread.

    type :: amg_level
        !! Matrix and interpolation operators for one hierarchy level.
        type(csr_matrix) :: a, p, pt
            !! Level operator, interpolation, and restriction.
        real(real64), allocatable, dimension(:) :: inverse_diagonal
            !! Reciprocal positive diagonal of A.
        real(real64) :: omega = 0.0d0
            !! Damping derived from an upper bound on the scaled spectrum.
    end type

    type, extends(linear_operator) :: amg_preconditioner
        !! Fixed hierarchy owning its matrices and coarse Cholesky factor.
        !! Applications use call-local workspace and do not modify this object.
        private
        type(amg_level), allocatable, dimension(:) :: levels
            !! Immutable matrices and Jacobi data at each level.
        real(real64), allocatable, dimension(:,:) :: coarse_factor
            !! Lower Cholesky factor unless the coarsest matrix is diagonal.
        integer :: nlevels = 0
            !! Number of initialized levels.
        logical :: diagonal_coarse = .false.
            !! Whether the final level can be solved by diagonal scaling.
    contains
        procedure :: size => amg_size
        procedure :: apply => amg_apply
        procedure :: level_count => amg_level_count
        procedure :: operator_nonzeros => amg_operator_nonzeros
        procedure :: storage_bytes => amg_storage_bytes
    end type

contains

! ------------------------------------------------------------------------------
subroutine amg_setup(a, preconditioner, flag)
    !! Prepare a fixed smoothed-aggregation hierarchy. Symmetry and positive
    !! definiteness are caller requirements; positive diagonals and the coarse
    !! Cholesky factor are checked, but do not establish either property.
    !! Rebuild after matrix changes unless reuse is validated by the caller.
    !! On failure, PRECONDITIONER is uninitialized and FLAG is nonzero.
    class(csr_matrix), intent(in) :: a
        !! Nonempty, finite, square scalar SPD matrix in valid CSR storage.
    type(amg_preconditioner), intent(out) :: preconditioner
        !! Prepared fixed approximate inverse, independently owning the data.
    integer, intent(out) :: flag
        !! LA_NO_ERROR on success; otherwise a CSR validation status,
        !! LA_MATRIX_NOT_SQUARE_ERROR, LA_CONVERGENCE_ERROR if coarsening
        !! stalls, LA_OUT_OF_MEMORY_ERROR for an index-capacity bound, or
        !! LA_POSITIVE_DEFINITE_ERROR / LA_INVALID_OPERATION_ERROR for
        !! invalid diagonal or coarse numerical data.
    type(amg_level), allocatable, dimension(:) :: levels
    type(csr_matrix) :: ap
    integer :: n, i, j, p, level, nc, info
    logical :: diagonal_coarse

    flag = validate_csr_storage(a)
    if (flag /= LA_NO_ERROR) return
    n = size(a, 1)
    if (size(a, 2) /= n) then
        flag = LA_MATRIX_NOT_SQUARE_ERROR
        return
    end if
    allocate(levels(max_levels))
    levels(1)%a = a
    diagonal_coarse = .false.
    do level = 1, max_levels
        n = size(levels(level)%a, 1)
        call prepare_diagonal(levels(level), flag)
        if (flag /= LA_NO_ERROR) return
        if (n <= coarse_limit) exit
        if (level == max_levels) then
            flag = LA_CONVERGENCE_ERROR
            return
        end if
        call build_interpolation(levels(level), nc, flag)
        if (flag /= LA_NO_ERROR) return
        if (nc >= n) then
            diagonal_coarse = is_diagonal(levels(level)%a)
            if (diagonal_coarse) then
                deallocate(levels(level)%p%row_indices, &
                    levels(level)%p%column_indices, levels(level)%p%values)
                exit
            end if
            flag = LA_CONVERGENCE_ERROR
            return
        end if
        ! Galerkin coarse operators use the same fixed interpolation on both
        ! sides, preserving symmetry for an SPD input in exact arithmetic.
        levels(level)%pt = transpose(levels(level)%p)
        if (.not.product_fits(levels(level)%a, levels(level)%p)) then
            flag = LA_OUT_OF_MEMORY_ERROR
            return
        end if
        ap = matmul(levels(level)%a, levels(level)%p)
        if (.not.product_fits(levels(level)%pt, ap)) then
            flag = LA_OUT_OF_MEMORY_ERROR
            return
        end if
        levels(level+1)%a = matmul(levels(level)%pt, ap)
    end do

    n = size(levels(level)%a, 1)
    if (.not.diagonal_coarse) then
        allocate(preconditioner%coarse_factor(n,n), source=0.0d0)
        do i = 1, n
            do p = levels(level)%a%row_indices(i), &
                levels(level)%a%row_indices(i+1)-1
                j = levels(level)%a%column_indices(p)
                preconditioner%coarse_factor(i,j) = levels(level)%a%values(p)
            end do
        end do
        call dpotrf('L', n, preconditioner%coarse_factor, n, info)
        if (info /= 0 .or. &
            .not.all(ieee_is_finite(preconditioner%coarse_factor))) then
            deallocate(preconditioner%coarse_factor)
            flag = LA_POSITIVE_DEFINITE_ERROR
            return
        end if
    end if
    call move_alloc(levels, preconditioner%levels)
    preconditioner%nlevels = level
    preconditioner%diagonal_coarse = diagonal_coarse
    flag = LA_NO_ERROR
end subroutine

! ------------------------------------------------------------------------------
pure function is_diagonal(a) result(diagonal)
    !! Test whether every stored off-diagonal entry is numerically zero.
    type(csr_matrix), intent(in) :: a
        !! Valid square CSR matrix.
    logical :: diagonal
        !! True when the matrix is diagonal.
    integer :: i, p
    diagonal = .false.
    do i = 1, size(a, 1)
        do p = a%row_indices(i), a%row_indices(i+1)-1
            if (a%column_indices(p) /= i .and. a%values(p) /= 0.0d0) return
        end do
    end do
    diagonal = .true.
end function

! ------------------------------------------------------------------------------
subroutine prepare_diagonal(level, flag)
    !! Prepare damped Jacobi from an upper bound on the scaled spectral radius.
    type(amg_level), intent(inout) :: level
        !! Level whose matrix is initialized.
    integer, intent(out) :: flag
        !! LA_NO_ERROR or a diagonal/numerical error.
    integer :: n, i, p
    real(real64) :: diagonal, row_sum, bound
    n = size(level%a, 1)
    allocate(level%inverse_diagonal(n))
    bound = 0.0d0
    do i = 1, n
        diagonal = 0.0d0
        row_sum = 0.0d0
        do p = level%a%row_indices(i), level%a%row_indices(i+1)-1
            row_sum = row_sum + abs(level%a%values(p))
            if (level%a%column_indices(p) == i) diagonal = level%a%values(p)
        end do
        if (diagonal <= 0.0d0 .or. .not.ieee_is_finite(row_sum)) then
            flag = LA_POSITIVE_DEFINITE_ERROR
            return
        end if
        level%inverse_diagonal(i) = 1.0d0 / diagonal
        bound = max(bound, row_sum / diagonal)
    end do
    if (.not.ieee_is_finite(bound) .or. bound <= 0.0d0 .or. &
        .not.all(ieee_is_finite(level%inverse_diagonal))) then
        flag = LA_INVALID_OPERATION_ERROR
        return
    end if
    level%omega = (4.0d0 / 3.0d0) / bound
    flag = LA_NO_ERROR
end subroutine

! ------------------------------------------------------------------------------
subroutine build_interpolation(level, nc, flag)
    !! Group adjacent unassigned unknowns and smooth piecewise constants.
    type(amg_level), intent(inout) :: level
        !! Fine matrix and prepared Jacobi scaling; receives interpolation.
    integer, intent(out) :: nc
        !! Number of aggregates.
    integer, intent(out) :: flag
        !! LA_NO_ERROR or an index-capacity error.
    integer :: n, i, j, k, p, count, idx, total
    integer, allocatable, dimension(:) :: aggregate, marker, slot, ptr
    real(real64) :: scale
    n = size(level%a, 1)
    allocate(aggregate(n), source=0)
    nc = 0
    ! Greedy aggregates contain at most eight adjacent unassigned unknowns.
    ! This simple first implementation depends on the input row ordering.
    do i = 1, n
        if (aggregate(i) /= 0) cycle
        nc = nc + 1
        aggregate(i) = nc
        count = 1
        do p = level%a%row_indices(i), level%a%row_indices(i+1)-1
            j = level%a%column_indices(p)
            if (aggregate(j) /= 0 .or. level%a%values(p) == 0.0d0) cycle
            aggregate(j) = nc
            count = count + 1
            if (count == 8) exit
        end do
    end do
    allocate(marker(nc), slot(nc), ptr(n+1), source=0)
    ptr(1) = 1
    do i = 1, n
        marker(aggregate(i)) = i
        count = 1
        do p = level%a%row_indices(i), level%a%row_indices(i+1)-1
            k = aggregate(level%a%column_indices(p))
            if (marker(k) == i) cycle
            marker(k) = i
            count = count + 1
        end do
        if (int(ptr(i),int64) + count > int(huge(total),int64)) then
            flag = LA_OUT_OF_MEMORY_ERROR
            return
        end if
        ptr(i+1) = ptr(i) + count
    end do
    total = ptr(n+1)-1
    level%p = create_empty_csr_matrix(n, nc, total)
    level%p%row_indices = ptr
    ! P = (I - omega*D**(-1)*A)*T, with T(i,aggregate(i)) = 1.
    marker = 0
    do i = 1, n
        idx = ptr(i)
        k = aggregate(i)
        marker(k) = i
        slot(k) = idx
        level%p%column_indices(idx) = k
        level%p%values(idx) = 1.0d0
        idx = idx + 1
        scale = level%omega * level%inverse_diagonal(i)
        do p = level%a%row_indices(i), level%a%row_indices(i+1)-1
            k = aggregate(level%a%column_indices(p))
            if (marker(k) /= i) then
                marker(k) = i
                slot(k) = idx
                level%p%column_indices(idx) = k
                idx = idx + 1
            end if
            level%p%values(slot(k)) = level%p%values(slot(k)) - &
                scale*level%a%values(p)
        end do
    end do
    flag = LA_NO_ERROR
end subroutine

! ------------------------------------------------------------------------------
logical function product_fits(a, b) result(fits)
    !! Conservative upper bound protects the existing 32-bit CSR product.
    type(csr_matrix), intent(in) :: a
        !! Left operand.
    type(csr_matrix), intent(in) :: b
        !! Right operand.
    integer :: i, p, j
    integer(int64) :: total, row
    total = 1
    fits = .false.
    do i = 1, size(a, 1)
        row = 0
        do p = a%row_indices(i), a%row_indices(i+1)-1
            j = a%column_indices(p)
            row = row + int(b%row_indices(j+1)-b%row_indices(j),int64)
        end do
        total = total + min(row, int(size(b,2),int64))
        if (total > int(huge(i),int64)) return
    end do
    fits = .true.
end function

! ------------------------------------------------------------------------------
pure function amg_size(this, dim) result(n)
    !! Query a dimension of the prepared approximate inverse.
    class(amg_preconditioner), intent(in) :: this
        !! Hierarchy to query.
    integer, intent(in) :: dim
        !! Dimension 1 or 2; other values return zero.
    integer :: n
        !! Matrix order, or zero when uninitialized.
    n = 0
    if (this%nlevels == 0) return
    if (dim == 1 .or. dim == 2) n = size(this%levels(1)%a, 1)
end function

! ------------------------------------------------------------------------------
pure function amg_level_count(this) result(n)
    !! Return the number of prepared levels, or zero if uninitialized.
    class(amg_preconditioner), intent(in) :: this
        !! Hierarchy to query.
    integer :: n
        !! Level count including the coarse level.
    n = this%nlevels
end function

! ------------------------------------------------------------------------------
pure function amg_operator_nonzeros(this) result(n)
    !! Return the total stored entries in all level matrices.
    class(amg_preconditioner), intent(in) :: this
        !! Hierarchy to query.
    integer(int64) :: n
        !! Level-matrix entries; excludes interpolation and workspace.
    integer :: i
    n = 0
    do i = 1, this%nlevels
        n = n + int(size(this%levels(i)%a%values),int64)
    end do
end function

! ------------------------------------------------------------------------------
pure function amg_storage_bytes(this) result(n)
    !! Estimate persistent numeric and index array storage in bytes.
    class(amg_preconditioner), intent(in) :: this
        !! Hierarchy to query.
    integer(int64) :: n
        !! Array payload only, excluding metadata, setup, and workspace.
    integer :: i
    n = 0
    do i = 1, this%nlevels
        n = n + csr_storage_bytes(this%levels(i)%a)
        n = n + csr_storage_bytes(this%levels(i)%p)
        n = n + csr_storage_bytes(this%levels(i)%pt)
        n = n + int(size(this%levels(i)%inverse_diagonal),int64) * &
            (storage_size(0.0d0)/8)
    end do
    if (allocated(this%coarse_factor)) then
        n = n + size(this%coarse_factor,kind=int64) * &
            (storage_size(0.0d0)/8)
    end if
end function

! ------------------------------------------------------------------------------
pure function csr_storage_bytes(a) result(n)
    !! Count the allocated CSR array payload without object metadata.
    type(csr_matrix), intent(in) :: a
        !! CSR matrix, possibly uninitialized.
    integer(int64) :: n
        !! Array payload in bytes.
    n = 0
    if (allocated(a%row_indices)) &
        n = n + size(a%row_indices,kind=int64) * (storage_size(0)/8)
    if (allocated(a%column_indices)) &
        n = n + size(a%column_indices,kind=int64) * (storage_size(0)/8)
    if (allocated(a%values)) &
        n = n + size(a%values,kind=int64) * (storage_size(0.0d0)/8)
end function

! ------------------------------------------------------------------------------
subroutine amg_apply(this, x, y)
    !! Apply one fixed V-cycle. Invalid dimensions, uninitialized data, or
    !! nonfinite input terminate with ERROR STOP.
    class(amg_preconditioner), intent(in) :: this
        !! Prepared hierarchy, unchanged by the application.
    real(real64), intent(in), dimension(:) :: x
        !! Finite right-hand side; must not overlap Y.
    real(real64), intent(out), dimension(:) :: y
        !! Approximate solution, with the same length as X.
    if (this%nlevels == 0) error stop 'AMG hierarchy is not initialized'
    if (size(x) /= this%size(2) .or. size(y) /= this%size(1)) &
        error stop 'AMG vector dimensions do not match the hierarchy'
    if (.not.all(ieee_is_finite(x))) error stop 'AMG input is not finite'
    call vcycle(this, 1, x, y)
end subroutine

! ------------------------------------------------------------------------------
recursive subroutine vcycle(this, level, b, x)
    !! Apply damped-Jacobi pre/post smoothing and a Galerkin correction.
    class(amg_preconditioner), intent(in) :: this
        !! Prepared hierarchy.
    integer, intent(in) :: level
        !! Current hierarchy level.
    real(real64), intent(in), dimension(:) :: b
        !! Level right-hand side.
    real(real64), intent(out), dimension(:) :: x
        !! Approximate solution starting from zero.
    real(real64), allocatable, dimension(:) :: residual, coarse_rhs, &
        correction, work
    real(real64), allocatable, dimension(:,:) :: rhs
    integer :: n, nc, info
    n = size(b)
    if (level == this%nlevels) then
        if (this%diagonal_coarse) then
            x = this%levels(level)%inverse_diagonal*b
            return
        end if
        allocate(rhs(n,1))
        rhs(:,1) = b
        call dpotrs('L', n, 1, this%coarse_factor, n, rhs, n, info)
        if (info /= 0) error stop 'AMG coarse solve failed'
        x = rhs(:,1)
        return
    end if
    nc = size(this%levels(level)%p, 2)
    allocate(residual(n), work(n), coarse_rhs(nc), correction(nc))
    x = this%levels(level)%omega * this%levels(level)%inverse_diagonal * b
    call csr_apply(this%levels(level)%a, x, work)
    residual = b - work
    call csr_apply(this%levels(level)%pt, residual, coarse_rhs)
    call vcycle(this, level+1, coarse_rhs, correction)
    call csr_apply(this%levels(level)%p, correction, work)
    x = x + work
    call csr_apply(this%levels(level)%a, x, work)
    x = x + this%levels(level)%omega * &
        this%levels(level)%inverse_diagonal * (b-work)
end subroutine

! ------------------------------------------------------------------------------
subroutine csr_apply(a, x, y)
    !! Multiply a prepared CSR matrix by a vector with guarded OpenMP.
    type(csr_matrix), intent(in) :: a
        !! Valid CSR matrix.
    real(real64), intent(in), dimension(:) :: x
        !! Input vector.
    real(real64), intent(out), dimension(:) :: y
        !! Product in caller-owned storage.
    integer :: i, p, threads
    real(real64) :: value
    threads = min(omp_get_max_threads(), omp_get_thread_limit(), &
        max(1, size(a%values)/parallel_nnz))
    if (threads > 1 .and. .not.omp_in_parallel()) then
        !$omp parallel do default(shared) private(i,p,value) schedule(static) &
        !$omp num_threads(threads)
        do i = 1, size(y)
            value = 0.0d0
            do p = a%row_indices(i), a%row_indices(i+1)-1
                value = value + a%values(p)*x(a%column_indices(p))
            end do
            y(i) = value
        end do
        !$omp end parallel do
    else
        do i = 1, size(y)
            value = 0.0d0
            do p = a%row_indices(i), a%row_indices(i+1)-1
                value = value + a%values(p)*x(a%column_indices(p))
            end do
            y(i) = value
        end do
    end if
end subroutine

end module
