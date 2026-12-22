! Copyright 2026 Jason Christopherson
! SPDX-License-Identifier: MIT

module linalg_pardiso
    !! Optional oneMKL PARDISO solver for real CSR systems.
    !!
    !! This module is built only by CMake when LINALG_ENABLE_MKL_PARDISO is ON.
    !! Solver objects are handles: assignment aliases the same factorization,
    !! and releasing or finalizing any alias invalidates every other alias.
    !! Do not mutate or release a handle while another thread is using it.
    !! Independent solve calls are serialized to protect PARDISO's state.
    use iso_c_binding, only : c_ptr, c_null_ptr, c_int64_t, c_double
    use iso_fortran_env, only : int64, real64
    use ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use linalg_sparse, only : csr_matrix, size, validate_csr_storage
    use linalg_linear_operators, only : checked_linear_solver
    use linalg_errors, only : LA_NO_ERROR, LA_INVALID_INPUT_ERROR, &
        LA_NOT_INITIALIZED_ERROR, LA_MATRIX_NOT_SQUARE_ERROR, &
        LA_MATRIX_FORMAT_ERROR, LA_MATRIX_DIMENSION_ERROR, &
        LA_OUT_OF_MEMORY_ERROR, LA_INVALID_OPERATION_ERROR, &
        LA_POSITIVE_DEFINITE_ERROR, LA_SINGULAR_MATRIX_ERROR
    implicit none
    private
    public :: pardiso_solver

    type :: pardiso_state
        !! Registry entry; its monotonically increasing ID prevents stale
        !! aliases from addressing a subsequently created solver.
        integer(int64) :: id = 0_int64
            !! Unique handle ID.
        integer(c_int64_t) :: n = 0_c_int64_t
            !! Matrix order in PARDISO's integer kind.
        integer(c_int64_t) :: mtype = 0_c_int64_t
            !! PARDISO matrix type.
        integer(c_int64_t) :: iparm(64) = 0_c_int64_t
            !! PARDISO control and diagnostic parameters.
        integer(c_int64_t) :: raw_status = 0_c_int64_t
            !! Status from the latest PARDISO phase.
        type(c_ptr) :: pt(64) = c_null_ptr
            !! Opaque PARDISO state.
        integer(c_int64_t), allocatable :: ia(:), ja(:), perm(:)
            !! Sorted one-based CSR structure and PARDISO permutation.
        integer, allocatable :: original_ia(:), original_ja(:)
            !! Original layout for validating refactorization.
        integer, allocatable :: source(:), mirror(:)
            !! Original value positions and their symmetric counterparts.
        real(c_double), allocatable :: values(:)
            !! Values corresponding to the PARDISO CSR structure.
        real(real64) :: symmetry_tolerance = -1.0d0
            !! Accepted asymmetry relative to the largest matrix entry, or
            !! negative to compare each pair of entries to roundoff.
        integer :: positive = 0
            !! Positive eigenvalues found by an indefinite factorization.
        integer :: negative = 0
            !! Negative eigenvalues found by an indefinite factorization.
        integer :: perturbed = 0
            !! Pivots that PARDISO replaced during factorization.
        logical :: analyzed = .false.
            !! True after a successful analysis.
        logical :: factored = .false.
            !! True after successful numerical factorization.
        logical :: invoked = .false.
            !! True once a PARDISO release phase is required.
        type(pardiso_state), pointer :: next => null()
            !! Next live registry entry.
    end type

    type(pardiso_state), pointer, save :: first => null()
    integer(int64), save :: next_id = 1_int64

    type, extends(checked_linear_solver) :: pardiso_solver
        !! Prepared PARDISO handle. Copies alias and do not own independent
        !! factors. Explicit RELEASE or finalization invalidates all aliases.
        private
        integer(int64) :: id = 0_int64
            !! Shared registry ID, or zero for an empty handle.
        integer :: order = 0
            !! Last analyzed order, retained by invalidated aliases.
    contains
        procedure, public :: analyze => pardiso_analyze
        procedure, public :: factor => pardiso_factor
        procedure, public :: solve => pardiso_solve
        procedure, public :: size => pardiso_size
        procedure, public :: release => pardiso_release
        procedure, public :: is_analyzed => pardiso_is_analyzed
        procedure, public :: is_factored => pardiso_is_factored
        procedure, public :: backend_status => pardiso_backend_status
        procedure, public :: eigenvalue_counts => pardiso_eigenvalue_counts
        procedure, private :: assign => pardiso_assign
        generic, public :: assignment(=) => assign
        final :: pardiso_finalize
    end type

    interface
        subroutine pardiso_64(pt, maxfct, mnum, mtype, phase, n, a, ia, ja, &
            perm, nrhs, iparm, msglvl, b, x, error) bind(c, name='pardiso_64')
            !! oneMKL's C ABI with 64-bit PARDISO integers.
            import c_ptr, c_int64_t, c_double
            type(c_ptr), intent(inout) :: pt(*)
                !! Opaque PARDISO state.
            integer(c_int64_t), intent(in) :: maxfct
                !! Number of factor sets.
            integer(c_int64_t), intent(in) :: mnum
                !! Selected factor set.
            integer(c_int64_t), intent(in) :: mtype
                !! Matrix type.
            integer(c_int64_t), intent(in) :: phase
                !! Requested PARDISO phase.
            integer(c_int64_t), intent(in) :: n
                !! Matrix order.
            real(c_double), intent(in) :: a(*)
                !! CSR values.
            integer(c_int64_t), intent(in) :: ia(*)
                !! CSR row pointers.
            integer(c_int64_t), intent(in) :: ja(*)
                !! CSR column indices.
            integer(c_int64_t), intent(inout) :: perm(*)
                !! PARDISO permutation workspace.
            integer(c_int64_t), intent(in) :: nrhs
                !! Number of right-hand sides.
            integer(c_int64_t), intent(inout) :: iparm(*)
                !! PARDISO controls and diagnostics.
            integer(c_int64_t), intent(in) :: msglvl
                !! PARDISO message level.
            real(c_double), intent(inout) :: b(*)
                !! Right-hand side or unused placeholder.
            real(c_double), intent(out) :: x(*)
                !! Solution or unused placeholder.
            integer(c_int64_t), intent(out) :: error
                !! Raw PARDISO status.
        end subroutine
    end interface
contains
! ------------------------------------------------------------------------------
subroutine pardiso_analyze(this, a, flag, matrix_type, symmetry_tolerance, &
    scaling, matching, pivoting, pivot_perturbation)
    !! Validate and analyze a matrix. Previous aliases are invalidated.
    !! Symmetric matrices must store both triangles with matching values and
    !! all diagonal entries; CSR rows may be unsorted. Failure leaves this
    !! handle unfactored and returns a linalg status.
    !!
    !! oneMKL's defaults apply to every numerical option that is omitted. The
    !! options are kept for all later factorizations. Matching and scaling are
    !! computed from the values given here, so analyze again if the values
    !! change enough to make them unsuitable.
    class(pardiso_solver), intent(inout) :: this
        !! Handle to replace.
    class(csr_matrix), intent(in) :: a
        !! Nonempty square matrix with finite values and unique CSR entries.
    integer, intent(out) :: flag
        !! Linalg status; use BACKEND_STATUS for the raw PARDISO code.
    character(len=*), optional, intent(in) :: matrix_type
        !! 'general' (default), 'positive_definite', or 'symmetric_indefinite'.
    real(real64), optional, intent(in) :: symmetry_tolerance
        !! Largest accepted difference between mirrored entries, relative to
        !! the largest entry of the matrix; finite and nonnegative. By default
        !! each pair must match to about 100 machine epsilons of its own size.
        !! Mirrored entries are averaged. Not valid for 'general'.
    logical, optional, intent(in) :: scaling
        !! Whether to scale rows and columns. By default oneMKL scales only
        !! general matrices. Not valid for 'positive_definite'.
    logical, optional, intent(in) :: matching
        !! Whether to permute large entries onto or near the diagonal by
        !! weighted matching. By default oneMKL does so only for general
        !! matrices. Not valid for 'positive_definite'.
    character(len=*), optional, intent(in) :: pivoting
        !! 'bunch_kaufman' for 1-by-1 and 2-by-2 pivots (oneMKL's default), or
        !! 'diagonal' for 1-by-1 pivots. Valid only for
        !! 'symmetric_indefinite'.
    integer, optional, intent(in) :: pivot_perturbation
        !! Pivots smaller than about 10**(-PIVOT_PERTURBATION) times the matrix
        !! norm are replaced by that size; nonnegative. oneMKL's defaults are 13
        !! for general and 8 for indefinite matrices. Not valid for
        !! 'positive_definite'.
    integer :: release_flag
    call this%release(release_flag)
    if (release_flag /= LA_NO_ERROR) then
        flag = release_flag
        return
    end if
    !$omp critical(linalg_pardiso_registry)
    call analyze_locked(this, a, flag, matrix_type, symmetry_tolerance, &
        scaling, matching, pivoting, pivot_perturbation)
    !$omp end critical(linalg_pardiso_registry)
end subroutine

! ------------------------------------------------------------------------------
impure elemental subroutine pardiso_assign(this, other)
    !! Replace this handle with an alias of OTHER, releasing the old handle.
    !! Assignment failure cannot return a status and terminates with an error.
    class(pardiso_solver), intent(inout) :: this
        !! Handle to replace; existing aliases are invalidated.
    class(pardiso_solver), intent(in) :: other
        !! Handle to alias.
    integer :: flag
    if (this%id == other%id) return
    call this%release(flag)
    if (flag /= LA_NO_ERROR) error stop 'PARDISO assignment release failed'
    this%id = other%id
    this%order = other%order
end subroutine

! ------------------------------------------------------------------------------
subroutine analyze_locked(this, a, flag, matrix_type, symmetry_tolerance, &
    scaling, matching, pivoting, pivot_perturbation)
    !! Construct sorted PARDISO CSR and analyze it under the registry lock.
    class(pardiso_solver), intent(inout) :: this
        !! Handle receiving the new registry ID.
    class(csr_matrix), intent(in) :: a
        !! Matrix to validate and convert.
    integer, intent(out) :: flag
        !! Linalg status.
    character(len=*), optional, intent(in) :: matrix_type
        !! Requested general, positive-definite, or symmetric-indefinite type.
    real(real64), optional, intent(in) :: symmetry_tolerance
        !! Accepted asymmetry relative to the largest entry.
    logical, optional, intent(in) :: scaling
        !! Whether to scale rows and columns.
    logical, optional, intent(in) :: matching
        !! Whether to use weighted matching.
    character(len=*), optional, intent(in) :: pivoting
        !! Requested pivoting method for indefinite matrices.
    integer, optional, intent(in) :: pivot_perturbation
        !! Negative decimal exponent of the smallest pivot.
    type(pardiso_state), pointer :: s
    integer, allocatable :: sorted(:)
    integer :: n, nnz, used, i, p, q, j, lo, hi, mid, partner, stat
    integer(c_int64_t) :: mtype, iparm(64)
    real(real64) :: scale
    flag = validate_csr_storage(a)
    if (flag /= LA_NO_ERROR) return
    n = size(a, 1)
    flag = LA_MATRIX_NOT_SQUARE_ERROR
    if (size(a, 2) /= n) return
    flag = LA_SINGULAR_MATRIX_ERROR
    if (size(a%values) == 0) return
    mtype = 11_c_int64_t
    if (present(matrix_type)) then
        select case (matrix_type)
        case ('general')
            mtype = 11_c_int64_t
        case ('positive_definite')
            mtype = 2_c_int64_t
        case ('symmetric_indefinite')
            mtype = -2_c_int64_t
        case default
            flag = LA_INVALID_INPUT_ERROR
            return
        end select
    end if
    call set_parameters(mtype, iparm, flag, scaling, matching, pivoting, &
        pivot_perturbation)
    if (flag /= LA_NO_ERROR) return
    if (present(symmetry_tolerance)) then
        flag = LA_INVALID_INPUT_ERROR
        if (mtype == 11 .or. .not.ieee_is_finite(symmetry_tolerance)) return
        if (symmetry_tolerance < 0.0d0) return
    end if
    flag = LA_OUT_OF_MEMORY_ERROR
    if (next_id == huge(next_id)) return
    allocate(s, stat=stat)
    if (stat /= 0) return
    s%id = next_id
    next_id = next_id+1_int64
    s%n = int(n,c_int64_t)
    s%mtype = mtype
    s%iparm = iparm
    if (present(symmetry_tolerance)) s%symmetry_tolerance = symmetry_tolerance
    s%next => first
    first => s
    this%id = s%id
    this%order = n
    nnz = size(a%values)
    allocate(s%original_ia(n+1), s%original_ja(nnz), sorted(nnz), &
        s%ia(n+1), s%perm(n), stat=stat)
    if (stat /= 0) return
    s%original_ia = a%row_indices
    s%original_ja = a%column_indices
    do i = 1, nnz
        sorted(i) = i
    end do
    do i = 1, n
        call sort_row(sorted, a%column_indices, a%row_indices(i), &
            a%row_indices(i+1)-1)
    end do
    used = 0
    do i = 1, n
        s%ia(i) = int(used,c_int64_t)+1_c_int64_t
        do p = a%row_indices(i), a%row_indices(i+1)-1
            j = a%column_indices(sorted(p))
            if (mtype == 11 .or. j >= i) used = used+1
        end do
    end do
    s%ia(n+1) = int(used,c_int64_t)+1_c_int64_t
    allocate(s%ja(used), s%source(used), s%mirror(used), s%values(used), &
        stat=stat)
    if (stat /= 0) return
    s%perm = 0_c_int64_t
    q = 0
    scale = maxval(abs(a%values))
    flag = LA_MATRIX_FORMAT_ERROR
    do i = 1, n
        partner = 0
        do p = a%row_indices(i), a%row_indices(i+1)-1
            j = a%column_indices(sorted(p))
            if (j == i) partner = 1
            if (mtype /= 11 .and. j < i) cycle
            q = q+1
            s%ja(q) = int(j,c_int64_t)
            s%source(q) = sorted(p)
            s%mirror(q) = sorted(p)
            if (mtype /= 11 .and. j /= i) then
                lo = a%row_indices(j)
                hi = a%row_indices(j+1)-1
                do while (lo <= hi)
                    mid = lo+(hi-lo)/2
                    if (a%column_indices(sorted(mid)) == i) exit
                    if (a%column_indices(sorted(mid)) < i) then
                        lo = mid+1
                    else
                        hi = mid-1
                    end if
                end do
                if (lo > hi) return
                s%mirror(q) = sorted(mid)
            end if
            if (.not.load_value(s, a, q, scale)) return
        end do
        if (mtype /= 11 .and. partner == 0) return
    end do
    ! Checking only upper entries is insufficient for lower-only entries.
    if (mtype /= 11 .and. 2*int(used,int64)-int(n,int64) /= nnz) return
    s%invoked = .true.
    call run_phase(s, 11_c_int64_t)
    flag = map_error(s)
    if (flag == LA_NO_ERROR) s%analyzed = .true.
end subroutine

! ------------------------------------------------------------------------------
subroutine set_parameters(mtype, iparm, flag, scaling, matching, pivoting, &
    pivot_perturbation)
    !! Validate the numerical options and translate them to PARDISO controls.
    integer(c_int64_t), intent(in) :: mtype
        !! PARDISO matrix type.
    integer(c_int64_t), intent(out) :: iparm(64)
        !! Controls; all zero requests oneMKL's defaults.
    integer, intent(out) :: flag
        !! LA_NO_ERROR or LA_INVALID_INPUT_ERROR.
    logical, optional, intent(in) :: scaling
        !! Whether to scale rows and columns.
    logical, optional, intent(in) :: matching
        !! Whether to use weighted matching.
    character(len=*), optional, intent(in) :: pivoting
        !! Requested pivoting method for indefinite matrices.
    integer, optional, intent(in) :: pivot_perturbation
        !! Negative decimal exponent of the smallest pivot.
    iparm = 0_c_int64_t
    flag = LA_NO_ERROR
    if (.not.(present(scaling) .or. present(matching) .or. &
        present(pivoting) .or. present(pivot_perturbation))) return
    flag = LA_INVALID_INPUT_ERROR
    if (mtype == 2) return
    ! IPARM(1) disables all defaults at once, so restate the nonzero ones.
    iparm(1) = 1_c_int64_t
    iparm(2) = 3_c_int64_t
    iparm(8) = 2_c_int64_t
    iparm(18) = -1_c_int64_t
    if (mtype == -2) then
        iparm(10) = 8_c_int64_t
        iparm(21) = 1_c_int64_t
    else
        iparm(10) = 13_c_int64_t
        iparm(11) = 1_c_int64_t
        iparm(13) = 1_c_int64_t
    end if
    if (present(scaling)) iparm(11) = merge(1_c_int64_t,0_c_int64_t,scaling)
    if (present(matching)) iparm(13) = merge(1_c_int64_t,0_c_int64_t,matching)
    if (present(pivoting)) then
        if (mtype /= -2) return
        select case (pivoting)
        case ('bunch_kaufman')
            iparm(21) = 1_c_int64_t
        case ('diagonal')
            iparm(21) = 0_c_int64_t
        case default
            return
        end select
    end if
    if (present(pivot_perturbation)) then
        if (pivot_perturbation < 0) return
        iparm(10) = int(pivot_perturbation,c_int64_t)
    end if
    flag = LA_NO_ERROR
end subroutine

! ------------------------------------------------------------------------------
function load_value(s, a, q, largest) result(symmetric)
    !! Store the average of an entry and its mirror if they agree.
    type(pardiso_state), intent(inout) :: s
        !! State with the source positions; receives the value.
    class(csr_matrix), intent(in) :: a
        !! Matrix with the analyzed layout.
    integer, intent(in) :: q
        !! Position in the PARDISO value array.
    real(real64), intent(in) :: largest
        !! Largest magnitude in the matrix.
    logical :: symmetric
        !! False if the entries differ by more than the tolerance.
    real(real64) :: left, right, allowed
    left = a%values(s%source(q))
    right = a%values(s%mirror(q))
    allowed = 0.5d0*s%symmetry_tolerance*largest
    if (s%symmetry_tolerance < 0.0d0) &
        allowed = 50.0d0*epsilon(0.0d0)*max(abs(left),abs(right))
    ! Halving first avoids overflow.
    symmetric = abs(left*0.5d0-right*0.5d0) <= allowed
    s%values(q) = left
    if (left /= right) s%values(q) = left*0.5d0+right*0.5d0
end function

! ------------------------------------------------------------------------------
recursive subroutine sort_row(index, column, left, right)
    !! Sort source positions in one CSR row by their column indices.
    integer, intent(inout) :: index(:)
        !! Original entry positions, reordered in the requested interval.
    integer, intent(in) :: column(:)
        !! Original column indices.
    integer, intent(in) :: left
        !! First entry of the interval.
    integer, intent(in) :: right
        !! Last entry of the interval.
    integer :: i, j, pivot, tmp
    if (left >= right) return
    i = left
    j = right
    pivot = column(index(left+(right-left)/2))
    do
        do while (column(index(i)) < pivot)
            i = i+1
        end do
        do while (column(index(j)) > pivot)
            j = j-1
        end do
        if (i > j) exit
        tmp = index(i)
        index(i) = index(j)
        index(j) = tmp
        i = i+1
        j = j-1
        if (i > j) exit
    end do
    if (left < j) call sort_row(index, column, left, j)
    if (i < right) call sort_row(index, column, i, right)
end subroutine

! ------------------------------------------------------------------------------
subroutine pardiso_factor(this, a, flag)
    !! Factor new values with precisely the analyzed CSR layout. Failure
    !! invalidates previous factors but retains the analysis when possible.
    class(pardiso_solver), intent(inout) :: this
        !! Analyzed handle.
    class(csr_matrix), intent(in) :: a
        !! Matrix with identical row pointers and column order to analysis.
    integer, intent(out) :: flag
        !! Linalg status; BACKEND_STATUS reports PARDISO's raw error.
    !$omp critical(linalg_pardiso_registry)
    call factor_locked(this, a, flag)
    !$omp end critical(linalg_pardiso_registry)
end subroutine

! ------------------------------------------------------------------------------
subroutine factor_locked(this, a, flag)
    !! Validate the layout and refactor numerical values under the lock.
    class(pardiso_solver), intent(in) :: this
        !! Analyzed handle.
    class(csr_matrix), intent(in) :: a
        !! Matrix with the analyzed layout.
    integer, intent(out) :: flag
        !! Linalg status.
    type(pardiso_state), pointer :: s
    integer :: q
    real(real64) :: scale
    s => lookup(this%id)
    flag = LA_NOT_INITIALIZED_ERROR
    if (.not.associated(s)) return
    s%factored = .false.
    if (.not.s%analyzed) return
    flag = validate_csr_storage(a)
    if (flag /= LA_NO_ERROR) return
    flag = LA_MATRIX_FORMAT_ERROR
    if (size(a,1) /= s%n .or. size(a,2) /= s%n) return
    if (size(a%column_indices) /= size(s%original_ja)) return
    if (any(a%row_indices /= s%original_ia)) return
    if (any(a%column_indices /= s%original_ja)) return
    scale = maxval(abs(a%values))
    do q = 1, size(s%source)
        if (.not.load_value(s, a, q, scale)) return
    end do
    call run_phase(s, 22_c_int64_t)
    flag = map_error(s)
    ! Later solve phases may overwrite these outputs.
    s%perturbed = int(s%iparm(14))
    s%positive = int(s%iparm(22))
    s%negative = int(s%iparm(23))
    if (flag == LA_NO_ERROR) s%factored = .true.
end subroutine

! ------------------------------------------------------------------------------
subroutine pardiso_solve(this, rhs, x, status)
    !! Solve a prepared system. Calls are serialized for PARDISO safety.
    !! X contains NaNs on failure; RHS and X must not overlap.
    class(pardiso_solver), intent(in) :: this
        !! Factored handle.
    real(real64), intent(in) :: rhs(:)
        !! Finite right-hand side.
    real(real64), intent(out) :: x(:)
        !! Caller-owned solution vector.
    integer, intent(out) :: status
        !! Linalg status; BACKEND_STATUS reports PARDISO's raw error.
    !$omp critical(linalg_pardiso_registry)
    call solve_locked(this, rhs, x, status)
    !$omp end critical(linalg_pardiso_registry)
end subroutine

! ------------------------------------------------------------------------------
subroutine solve_locked(this, rhs, x, flag)
    !! Solve with private RHS storage while holding the registry lock.
    class(pardiso_solver), intent(in) :: this
        !! Factored handle.
    real(real64), intent(in) :: rhs(:)
        !! Right-hand side.
    real(real64), intent(out) :: x(:)
        !! Solution, or NaNs on failure.
    integer, intent(out) :: flag
        !! Linalg status.
    type(pardiso_state), pointer :: s
    real(real64), allocatable :: b(:)
    integer :: stat
    x = ieee_value(0.0d0,ieee_quiet_nan)
    s => lookup(this%id)
    flag = LA_NOT_INITIALIZED_ERROR
    if (.not.associated(s)) return
    if (.not.s%factored) return
    flag = LA_MATRIX_DIMENSION_ERROR
    if (size(rhs) /= s%n .or. size(x) /= s%n) return
    flag = LA_INVALID_INPUT_ERROR
    if (.not.all(ieee_is_finite(rhs))) return
    flag = LA_OUT_OF_MEMORY_ERROR
    allocate(b(size(rhs)), stat=stat)
    if (stat /= 0) return
    b = rhs
    call pardiso_64(s%pt, 1_c_int64_t, 1_c_int64_t, s%mtype, &
        33_c_int64_t, s%n, s%values, s%ia, s%ja, s%perm, &
        1_c_int64_t, s%iparm, 0_c_int64_t, b, x, s%raw_status)
    flag = map_error(s)
    if (flag == LA_NO_ERROR) then
        if (.not.all(ieee_is_finite(x))) flag = LA_INVALID_OPERATION_ERROR
    end if
    if (flag /= LA_NO_ERROR) x = ieee_value(0.0d0,ieee_quiet_nan)
end subroutine

! ------------------------------------------------------------------------------
pure function pardiso_size(this, dim) result(n)
    !! Return the last analyzed order for either dimension, or zero otherwise.
    class(pardiso_solver), intent(in) :: this
        !! Handle to query; released aliases may retain their former order.
    integer, intent(in) :: dim
        !! Dimension, one or two.
    integer :: n
        !! System order, or zero for an invalid dimension.
    n = 0
    if (dim == 1 .or. dim == 2) n = this%order
end function

! ------------------------------------------------------------------------------
subroutine pardiso_release(this, flag)
    !! Release a handle and invalidate its aliases. Releasing an already
    !! invalidated handle succeeds. Callers must inspect FLAG.
    class(pardiso_solver), intent(inout) :: this
        !! Handle to release.
    integer, intent(out) :: flag
        !! LA_NO_ERROR or LA_INVALID_OPERATION_ERROR on a PARDISO failure.
    !$omp critical(linalg_pardiso_registry)
    call release_locked(this%id, flag)
    if (flag == LA_NO_ERROR) then
        this%id = 0_int64
        this%order = 0
    end if
    !$omp end critical(linalg_pardiso_registry)
end subroutine

! ------------------------------------------------------------------------------
impure elemental subroutine pardiso_finalize(this)
    !! Release the underlying state when a handle leaves scope.
    type(pardiso_solver), intent(inout) :: this
        !! Handle being finalized.
    integer :: flag
    call this%release(flag)
    if (flag /= LA_NO_ERROR) error stop 'PARDISO release failed'
end subroutine

! ------------------------------------------------------------------------------
subroutine release_locked(id, flag)
    !! Destroy the matching live registry entry while holding the lock.
    integer(int64), intent(in) :: id
        !! Handle ID; absent IDs are already released.
    integer, intent(out) :: flag
        !! Linalg status.
    type(pardiso_state), pointer :: s, previous
    nullify(previous)
    s => first
    flag = LA_NO_ERROR
    do while (associated(s))
        if (s%id == id) then
            if (s%invoked) then
                call run_phase(s, -1_c_int64_t)
                if (s%raw_status /= 0) then
                    flag = LA_INVALID_OPERATION_ERROR
                    return
                end if
            end if
            if (associated(previous)) then
                previous%next => s%next
            else
                first => s%next
            end if
            deallocate(s)
            return
        end if
        previous => s
        s => s%next
    end do
end subroutine

! ------------------------------------------------------------------------------
function lookup(id) result(s)
    !! Find a live registry entry while the caller holds the lock.
    integer(int64), intent(in) :: id
        !! Monotonically allocated handle ID.
    type(pardiso_state), pointer :: s
        !! Matching state, or a disassociated pointer.
    s => first
    do while (associated(s))
        if (s%id == id) return
        s => s%next
    end do
end function

! ------------------------------------------------------------------------------
subroutine run_phase(s, phase)
    !! Execute a PARDISO phase that does not consume right-hand sides.
    type(pardiso_state), intent(inout) :: s
        !! Prepared PARDISO state and destination for its raw status.
    integer(c_int64_t), intent(in) :: phase
        !! PARDISO analysis, factorization, or release phase.
    real(c_double) :: b(1), x(1)
    b = 0.0d0
    call pardiso_64(s%pt, 1_c_int64_t, 1_c_int64_t, s%mtype, phase, &
        s%n, s%values, s%ia, s%ja, s%perm, 1_c_int64_t, s%iparm, &
        0_c_int64_t, b, x, s%raw_status)
end subroutine

! ------------------------------------------------------------------------------
function map_error(s) result(flag)
    !! Translate a PARDISO result into the closest supported linalg status.
    type(pardiso_state), intent(in) :: s
        !! State containing the matrix type and raw error code.
    integer :: flag
        !! Linalg status; the original code remains available in the state.
    select case (s%raw_status)
    case (0)
        flag = LA_NO_ERROR
    case (-2, -8, -9)
        flag = LA_OUT_OF_MEMORY_ERROR
    case (-4)
        flag = LA_SINGULAR_MATRIX_ERROR
        if (s%mtype == 2) flag = LA_POSITIVE_DEFINITE_ERROR
    case default
        flag = LA_INVALID_OPERATION_ERROR
    end select
end function

! ------------------------------------------------------------------------------
function pardiso_is_analyzed(this) result(ready)
    !! Report whether the shared handle has a completed analysis.
    class(pardiso_solver), intent(in) :: this
        !! Handle to query.
    logical :: ready
        !! False for missing or invalidated handles.
    type(pardiso_state), pointer :: s
    !$omp critical(linalg_pardiso_registry)
    s => lookup(this%id)
    ready = .false.
    if (associated(s)) ready = s%analyzed
    !$omp end critical(linalg_pardiso_registry)
end function

! ------------------------------------------------------------------------------
function pardiso_is_factored(this) result(ready)
    !! Report whether the shared handle has numerical factors.
    class(pardiso_solver), intent(in) :: this
        !! Handle to query.
    logical :: ready
        !! False for missing or invalidated handles.
    type(pardiso_state), pointer :: s
    !$omp critical(linalg_pardiso_registry)
    s => lookup(this%id)
    ready = .false.
    if (associated(s)) ready = s%factored
    !$omp end critical(linalg_pardiso_registry)
end function

! ------------------------------------------------------------------------------
subroutine pardiso_eigenvalue_counts(this, positive, negative, flag, perturbed)
    !! Count the positive and negative eigenvalues of the factored symmetric
    !! matrix. For a stiffness matrix shifted by a trial eigenvalue, NEGATIVE
    !! is the number of eigenvalues below the shift.
    class(pardiso_solver), intent(in) :: this
        !! Handle factored as 'symmetric_indefinite' or 'positive_definite'.
    integer, intent(out) :: positive
        !! Number of positive eigenvalues, or zero on failure.
    integer, intent(out) :: negative
        !! Number of negative eigenvalues, or zero on failure.
    integer, intent(out) :: flag
        !! LA_NO_ERROR, LA_NOT_INITIALIZED_ERROR without factors, or
        !! LA_INVALID_OPERATION_ERROR for a general matrix.
    integer, optional, intent(out) :: perturbed
        !! Pivots that PARDISO replaced. If this is not zero the matrix is
        !! nearly singular and the counts may be wrong.
    type(pardiso_state), pointer :: s
    positive = 0
    negative = 0
    if (present(perturbed)) perturbed = 0
    flag = LA_NOT_INITIALIZED_ERROR
    !$omp critical(linalg_pardiso_registry)
    s => lookup(this%id)
    if (associated(s)) then
        if (s%factored) then
            select case (s%mtype)
            case (2)
                positive = int(s%n)
                flag = LA_NO_ERROR
            case (-2)
                positive = s%positive
                negative = s%negative
                if (present(perturbed)) perturbed = s%perturbed
                flag = LA_NO_ERROR
            case default
                flag = LA_INVALID_OPERATION_ERROR
            end select
        end if
    end if
    !$omp end critical(linalg_pardiso_registry)
end subroutine

! ------------------------------------------------------------------------------
function pardiso_backend_status(this) result(code)
    !! Return the raw code from the most recent PARDISO phase.
    class(pardiso_solver), intent(in) :: this
        !! Handle to query.
    integer(int64) :: code
        !! Raw code, or zero if there is no live handle.
    type(pardiso_state), pointer :: s
    !$omp critical(linalg_pardiso_registry)
    s => lookup(this%id)
    code = 0_int64
    if (associated(s)) code = int(s%raw_status,int64)
    !$omp end critical(linalg_pardiso_registry)
end function
end module
