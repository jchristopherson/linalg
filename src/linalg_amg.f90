! Copyright 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linalg_amg
    !! Smoothed-aggregation AMG for assembled scalar SPD systems. The fixed
    !! V-cycle is an approximate inverse suitable for right-preconditioned
    !! GMRES. Hierarchy construction is CPU-only.
    use iso_fortran_env, only : real64, int64
    use ieee_arithmetic, only : ieee_is_finite
    use omp_lib, only : omp_in_parallel, omp_get_max_threads, &
        omp_get_thread_limit, omp_get_thread_num
    use lapack, only : dpotrf, dpotrs
    use linalg_linear_operators, only : linear_operator
    use linalg_sparse, only : csr_matrix, size, create_empty_csr_matrix, &
        validate_csr_storage, csr_matmul_checked, csr_transpose_checked, &
        csr_indexed_matmul_checked
    use linalg_errors, only : LA_NO_ERROR, LA_MATRIX_NOT_SQUARE_ERROR, &
        LA_CONVERGENCE_ERROR, LA_OUT_OF_MEMORY_ERROR, &
        LA_POSITIVE_DEFINITE_ERROR, LA_INVALID_OPERATION_ERROR, &
        LA_INVALID_INPUT_ERROR, LA_MATRIX_DIMENSION_ERROR
    implicit none
    private
    public :: amg_preconditioner
    public :: amg_setup
    public :: elasticity_amg_setup
    public :: AMG_RESTRICTION_TRANSPOSE
    public :: AMG_RESTRICTION_INDEXED
    public :: AMG_RESTRICTION_SCATTER

    integer, parameter :: AMG_RESTRICTION_TRANSPOSE = 1
        !! Store the complete interpolation transpose.
    integer, parameter :: AMG_RESTRICTION_INDEXED = 2
        !! Store transpose indices referencing interpolation values.
    integer, parameter :: AMG_RESTRICTION_SCATTER = 3
        !! Apply restriction by scattering interpolation entries.

    integer, parameter :: max_levels = 20, coarse_limit = 64
        !! Bounds on hierarchy depth and dense coarse factorization order.
    integer, parameter :: parallel_nnz = 50000
        !! Minimum estimated sparse work per requested OpenMP thread.

    type :: restriction_index
        !! Transposed interpolation structure referring to P's value array.
        integer, allocatable, dimension(:) :: rows, columns, positions
            !! CSR row pointers, fine-row indices, and positions in P.
    end type

    type :: amg_level
        !! Matrix and interpolation operators for one hierarchy level.
        type(csr_matrix) :: a, p, pt
            !! Level operator, interpolation, and restriction.
        type(restriction_index) :: indexed
            !! Optional transpose structure without duplicated values.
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
        integer :: restriction = AMG_RESTRICTION_TRANSPOSE
            !! Storage and application strategy for restriction.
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
subroutine amg_setup(a, preconditioner, flag, restriction)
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
        !! LA_MATRIX_NOT_SQUARE_ERROR, LA_INVALID_INPUT_ERROR for an invalid
        !! restriction strategy, LA_CONVERGENCE_ERROR if coarsening stalls,
        !! LA_OUT_OF_MEMORY_ERROR for checked allocations or CSR index capacity,
        !! or
        !! LA_POSITIVE_DEFINITE_ERROR / LA_INVALID_OPERATION_ERROR for
        !! invalid diagonal or coarse numerical data.
    integer, optional, intent(in) :: restriction
        !! AMG_RESTRICTION_TRANSPOSE (default), AMG_RESTRICTION_INDEXED, or
        !! AMG_RESTRICTION_SCATTER. Invalid values return
        !! LA_INVALID_INPUT_ERROR.
    integer :: mode

    mode = AMG_RESTRICTION_TRANSPOSE
    if (present(restriction)) mode = restriction
    if (.not.valid_restriction(mode)) then
        flag = LA_INVALID_INPUT_ERROR
        return
    end if
    call build_hierarchy(a, preconditioner, flag, mode)
end subroutine

! ------------------------------------------------------------------------------
subroutine elasticity_amg_setup(a, preconditioner, flag, nodes, coordinates, &
    components, candidates, restriction)
    !! Prepare an elasticity-aware smoothed-aggregation preconditioner.
    !!
    !! Exactly one of COORDINATES and CANDIDATES is required. The former
    !! constructs translations and rotations for two- or three-dimensional
    !! displacements; the latter accepts arbitrary near-nullspace candidates.
    !! Nodal aggregation supports arbitrary equation ordering and partially
    !! eliminated nodes. Isolated diagonal equations are left to the smoother.
    !! The matrix must be symmetric positive definite; these properties are
    !! caller requirements, not established by setup.
    !! On failure PRECONDITIONER is uninitialized and FLAG is nonzero.
    class(csr_matrix), intent(in) :: a
        !! Nonempty, finite, square SPD matrix in valid CSR storage.
    type(amg_preconditioner), intent(out) :: preconditioner
        !! Prepared fixed approximate inverse, independently owning its data.
    integer, intent(out) :: flag
        !! LA_NO_ERROR on success; otherwise a CSR validation status,
        !! LA_MATRIX_NOT_SQUARE_ERROR, LA_MATRIX_DIMENSION_ERROR for mismatched
        !! array shapes, LA_INVALID_INPUT_ERROR for invalid mode inputs,
        !! LA_CONVERGENCE_ERROR if coarsening stalls, LA_OUT_OF_MEMORY_ERROR
        !! for checked allocation or index capacity, or a numerical error.
    integer, intent(in), dimension(:) :: nodes
        !! Positive node index for each matrix row; indices need not be dense.
    real(real64), optional, intent(in), dimension(:,:) :: coordinates
        !! Finite coordinates, shaped (2 or 3, at least MAXVAL(NODES)).
        !! Column indices correspond to NODES. Requires COMPONENTS.
    integer, optional, intent(in), dimension(:) :: components
        !! Displacement component for each row, from 1 to coordinate dimension.
        !! No node may contain the same component twice. Only with COORDINATES.
    real(real64), optional, intent(in), dimension(:,:) :: candidates
        !! Finite (matrix order, number of modes) near-nullspace vectors, with
        !! 1 through matrix order columns and at least one nonzero entry.
        !! Only without COORDINATES.
    integer, optional, intent(in) :: restriction
        !! AMG_RESTRICTION_TRANSPOSE (default), AMG_RESTRICTION_INDEXED, or
        !! AMG_RESTRICTION_SCATTER. Invalid values return
        !! LA_INVALID_INPUT_ERROR.
    real(real64), allocatable, dimension(:,:) :: modes, xyz
    real(real64) :: scale
    integer, allocatable, dimension(:,:) :: seen
    integer, allocatable, dimension(:) :: groups, keys, ids
    integer :: n, d, i, component, j, stat, slot, ngroups, capacity, mode

    mode = AMG_RESTRICTION_TRANSPOSE
    if (present(restriction)) mode = restriction
    flag = LA_INVALID_INPUT_ERROR
    if (.not.valid_restriction(mode)) return
    flag = validate_csr_storage(a)
    if (flag /= LA_NO_ERROR) return
    n = size(a, 1)
    if (size(a, 2) /= n) then
        flag = LA_MATRIX_NOT_SQUARE_ERROR
        return
    end if
    flag = LA_MATRIX_DIMENSION_ERROR
    if (size(nodes) /= n) return
    flag = LA_INVALID_INPUT_ERROR
    if (n < 1 .or. (present(coordinates) .eqv. present(candidates))) return
    if (any(nodes < 1)) return
    flag = LA_OUT_OF_MEMORY_ERROR
    if (int(n,int64) + int(n,int64)/2_int64 + 1_int64 > &
        int(huge(n),int64)) return
    capacity = n + n/2 + 1
    allocate(groups(n), keys(capacity), ids(capacity), stat=stat)
    if (stat /= 0) then
        flag = LA_OUT_OF_MEMORY_ERROR
        return
    end if
    keys = 0
    ngroups = 0
    do i = 1, n
        slot = modulo(nodes(i), capacity) + 1
        do while (keys(slot) /= 0 .and. keys(slot) /= nodes(i))
            slot = modulo(slot, capacity) + 1
        end do
        if (keys(slot) == 0) then
            ngroups = ngroups + 1
            keys(slot) = nodes(i)
            ids(slot) = ngroups
        end if
        groups(i) = ids(slot)
    end do
    deallocate(keys, ids)
    flag = LA_INVALID_INPUT_ERROR
    if (present(coordinates)) then
        if (.not.present(components)) return
        d = size(coordinates, 1)
        if (d /= 2 .and. d /= 3) return
        flag = LA_MATRIX_DIMENSION_ERROR
        if (size(components) /= n .or. &
            size(coordinates,2) < maxval(nodes)) return
        flag = LA_INVALID_INPUT_ERROR
        if (.not.all(ieee_is_finite(coordinates))) return
        if (any(components < 1) .or. any(components > d)) return
        flag = LA_OUT_OF_MEMORY_ERROR
        if (int(n,int64)*int(3*(d-1),int64) > int(huge(n),int64)) return
        allocate(seen(d,ngroups), xyz(d,n), &
            modes(n,3*(d-1)), stat=stat)
        if (stat /= 0) then
            flag = LA_OUT_OF_MEMORY_ERROR
            return
        end if
        flag = LA_INVALID_INPUT_ERROR
        seen = 0
        do i = 1, n
            component = components(i)
            if (seen(component,groups(i)) /= 0) return
            seen(component,groups(i)) = 1
        end do
        do j = 1, d
            xyz(j,:) = coordinates(j,nodes) - coordinates(j,nodes(1))
        end do
        if (.not.all(ieee_is_finite(xyz))) return
        ! A common scale preserves rotations about all coordinate axes.
        scale = maxval(abs(xyz))
        if (scale > 0.0d0) xyz = xyz/scale
        modes = 0.0d0
        do i = 1, n
            component = components(i)
            modes(i,component) = 1.0d0
            if (d == 2) then
                if (component == 1) modes(i,3) = -xyz(2,i)
                if (component == 2) modes(i,3) = xyz(1,i)
            else
                if (component == 1) then
                    modes(i,5) = xyz(3,i)
                    modes(i,6) = -xyz(2,i)
                else if (component == 2) then
                    modes(i,4) = -xyz(3,i)
                    modes(i,6) = xyz(1,i)
                else
                    modes(i,4) = xyz(2,i)
                    modes(i,5) = -xyz(1,i)
                end if
            end if
        end do
    else
        if (present(components)) return
        flag = LA_MATRIX_DIMENSION_ERROR
        if (size(candidates,1) /= n) return
        flag = LA_INVALID_INPUT_ERROR
        if (size(candidates,2) < 1 .or. size(candidates,2) > n) return
        if (.not.all(ieee_is_finite(candidates))) return
        flag = LA_OUT_OF_MEMORY_ERROR
        if (int(n,int64)*int(size(candidates,2),int64) > &
            int(huge(n),int64)) return
        allocate(modes(n,size(candidates,2)), stat=stat)
        if (stat /= 0) then
            flag = LA_OUT_OF_MEMORY_ERROR
            return
        end if
        modes = candidates
        flag = LA_INVALID_INPUT_ERROR
    end if
    do j = 1, size(modes,2)
        scale = norm2(modes(:,j))
        if (.not.ieee_is_finite(scale)) then
            flag = LA_INVALID_INPUT_ERROR
            return
        end if
        if (scale > 0.0d0) modes(:,j) = modes(:,j)/scale
    end do
    if (.not.any(modes /= 0.0d0)) return
    if (allocated(seen)) deallocate(seen)
    if (allocated(xyz)) deallocate(xyz)
    call build_hierarchy(a, preconditioner, flag, mode, modes, groups)
end subroutine

! ------------------------------------------------------------------------------
pure logical function valid_restriction(mode) result(valid)
    !! Check whether MODE selects a supported restriction strategy.
    integer, intent(in) :: mode
        !! Requested restriction strategy.
    valid = mode == AMG_RESTRICTION_TRANSPOSE .or. &
        mode == AMG_RESTRICTION_INDEXED .or. &
        mode == AMG_RESTRICTION_SCATTER
end function

! ------------------------------------------------------------------------------
subroutine build_hierarchy(a, preconditioner, flag, restriction, &
    candidates, nodes)
    !! Construct the shared hierarchy from scalar or nodal interpolation.
    !! Reports setup failures through FLAG without initializing PRECONDITIONER.
    class(csr_matrix), intent(in) :: a
        !! Matrix defining the finest level.
    type(amg_preconditioner), intent(out) :: preconditioner
        !! Hierarchy on success; otherwise uninitialized.
    integer, intent(out) :: flag
        !! LA_NO_ERROR on success; otherwise an error status.
    integer, intent(in) :: restriction
        !! Valid restriction storage and application strategy.
    real(real64), allocatable, optional, intent(inout), dimension(:,:) :: &
        candidates
        !! Scratch near-nullspace modes, consumed for nodal aggregation.
    integer, allocatable, optional, intent(inout), dimension(:) :: nodes
        !! Scratch compact node mapping, consumed with CANDIDATES.
    type(amg_level), allocatable, dimension(:) :: levels
    real(real64), allocatable, dimension(:,:) :: modes, next_modes
    integer, allocatable, dimension(:) :: groups, next_groups
    integer :: n, i, j, p, level, nc, info, stat
    logical :: diagonal_coarse

    flag = validate_csr_storage(a)
    if (flag /= LA_NO_ERROR) return
    n = size(a, 1)
    if (size(a, 2) /= n) then
        flag = LA_MATRIX_NOT_SQUARE_ERROR
        return
    end if
    allocate(levels(max_levels), stat=stat)
    if (stat /= 0) then
        flag = LA_OUT_OF_MEMORY_ERROR
        return
    end if
    levels(1)%a = a
    if (present(candidates)) then
        call move_alloc(candidates, modes)
        call move_alloc(nodes, groups)
    end if
    diagonal_coarse = .false.
    do level = 1, max_levels
        n = size(levels(level)%a, 1)
        call prepare_diagonal(levels(level), flag)
        if (flag /= LA_NO_ERROR) return
        if (n <= coarse_limit) exit
        if (present(candidates)) then
            if (is_diagonal(levels(level)%a)) then
                diagonal_coarse = .true.
                exit
            end if
            call mask_isolated_rows(levels(level)%a, modes)
        end if
        if (level == max_levels) then
            flag = LA_CONVERGENCE_ERROR
            return
        end if
        if (present(candidates)) then
            call build_elastic_interpolation(levels(level), modes, groups, &
                next_modes, next_groups, nc, flag)
            if (flag == LA_NO_ERROR) then
                call move_alloc(next_modes, modes)
                call move_alloc(next_groups, groups)
            end if
        else
            call build_interpolation(levels(level), nc, flag)
        end if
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
        block
            type(csr_matrix) :: ap
            type(restriction_index) :: indexed
            call csr_matmul_checked(levels(level)%a, levels(level)%p, ap, flag)
            if (flag /= LA_NO_ERROR) return
            if (restriction == AMG_RESTRICTION_TRANSPOSE) then
                call csr_transpose_checked(levels(level)%p, &
                    levels(level)%pt, flag)
                if (flag /= LA_NO_ERROR) return
                call csr_matmul_checked(levels(level)%pt, ap, &
                    levels(level+1)%a, flag)
            else
                call build_restriction_index(levels(level)%p, indexed, flag)
                if (flag /= LA_NO_ERROR) return
                call csr_indexed_matmul_checked(levels(level)%p%values, &
                    indexed%columns, indexed%rows, indexed%positions, &
                    ap, levels(level+1)%a, flag)
                if (restriction == AMG_RESTRICTION_INDEXED .and. &
                    flag == LA_NO_ERROR) then
                    call move_alloc(indexed%rows, levels(level)%indexed%rows)
                    call move_alloc(indexed%columns, &
                        levels(level)%indexed%columns)
                    call move_alloc(indexed%positions, &
                        levels(level)%indexed%positions)
                end if
            end if
            if (flag /= LA_NO_ERROR) return
        end block
    end do

    n = size(levels(level)%a, 1)
    if (.not.diagonal_coarse) then
        allocate(preconditioner%coarse_factor(n,n), source=0.0d0, stat=stat)
        if (stat /= 0) then
            flag = LA_OUT_OF_MEMORY_ERROR
            return
        end if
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
    preconditioner%restriction = restriction
    preconditioner%diagonal_coarse = diagonal_coarse
    flag = LA_NO_ERROR
end subroutine

! ------------------------------------------------------------------------------
subroutine build_restriction_index(p, indexed, flag)
    !! Transpose P's structure while retaining references to its values.
    type(csr_matrix), intent(in) :: p
        !! Valid interpolation matrix whose entries remain unchanged.
    type(restriction_index), intent(out) :: indexed
        !! Transposed row pointers, fine rows, and P-value positions.
    integer, intent(out) :: flag
        !! LA_NO_ERROR or LA_OUT_OF_MEMORY_ERROR.
    integer, allocatable, dimension(:) :: next
    integer :: nc, nnz, i, j, entry, position, stat

    nc = size(p, 2)
    nnz = size(p%values)
    flag = LA_OUT_OF_MEMORY_ERROR
    if (nc == huge(nc)) return
    allocate(indexed%rows(nc+1), indexed%columns(nnz), &
        indexed%positions(nnz), next(nc), stat=stat)
    if (stat /= 0) return
    indexed%rows = 0
    do entry = 1, nnz
        j = p%column_indices(entry)
        indexed%rows(j+1) = indexed%rows(j+1) + 1
    end do
    indexed%rows(1) = 1
    do j = 2, nc+1
        indexed%rows(j) = indexed%rows(j) + indexed%rows(j-1)
    end do
    next = indexed%rows(:nc)
    do i = 1, size(p, 1)
        do entry = p%row_indices(i), p%row_indices(i+1)-1
            j = p%column_indices(entry)
            position = next(j)
            indexed%columns(position) = i
            indexed%positions(position) = entry
            next(j) = position+1
        end do
    end do
    flag = LA_NO_ERROR
end subroutine

! ------------------------------------------------------------------------------
subroutine mask_isolated_rows(a, modes)
    !! Leave isolated diagonal equations to the level smoother.
    type(csr_matrix), intent(in) :: a
        !! Valid symmetric level matrix.
    real(real64), intent(inout), dimension(:,:) :: modes
        !! Level candidates; isolated rows are set to zero.
    integer :: i, p
    logical :: isolated

    do i = 1, size(a, 1)
        isolated = .true.
        do p = a%row_indices(i), a%row_indices(i+1)-1
            if (a%column_indices(p) /= i .and. a%values(p) /= 0.0d0) then
                isolated = .false.
                exit
            end if
        end do
        if (isolated) modes(i,:) = 0.0d0
    end do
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
subroutine build_elastic_interpolation(level, modes, nodes, coarse_modes, &
    coarse_nodes, nc, flag)
    !! Aggregate connected nodes, form local mode bases, and smooth them.
    !! Returns a nonzero FLAG on coarsening, allocation, index-capacity, or
    !! interpolation-invariant failure.
    type(amg_level), intent(inout) :: level
        !! Matrix and Jacobi scaling; receives the interpolation matrix.
    real(real64), intent(in), dimension(:,:) :: modes
        !! Near-nullspace candidates at this level, one per column.
    integer, intent(in), dimension(:) :: nodes
        !! Compact group index for each row.
    real(real64), allocatable, intent(out), dimension(:,:) :: coarse_modes
        !! Candidate coefficients in the tentative coarse basis.
    integer, allocatable, intent(out), dimension(:) :: coarse_nodes
        !! Aggregate index of each coarse unknown.
    integer, intent(out) :: nc
        !! Number of coarse unknowns.
    integer, intent(out) :: flag
        !! LA_NO_ERROR, LA_CONVERGENCE_ERROR, LA_OUT_OF_MEMORY_ERROR, or
        !! LA_INVALID_OPERATION_ERROR if the product pattern is inconsistent.
    integer :: n, nm, nn, na, i, j, k, p, row, other, group_size, &
        row_count, m, r, pass, pos, total, stat
    integer, allocatable, dimension(:) :: head, next, aggregate, ahead, &
        anext, rows, ranks, offsets, slot
    real(real64), allocatable, dimension(:,:) :: q
    real(real64), allocatable, dimension(:) :: work
    real(real64) :: original_norm, residual_norm, projection
    type(csr_matrix) :: tentative

    n = size(nodes)
    nm = size(modes,2)
    nn = maxval(nodes)
    flag = LA_OUT_OF_MEMORY_ERROR
    if (int(n,int64)*int(nm,int64) > int(huge(n),int64)) return
    allocate(head(nn), next(n), aggregate(nn), ahead(nn), anext(n), &
        rows(n), ranks(nn), offsets(nn+1), q(n,nm), work(n), stat=stat)
    if (stat /= 0) return
    head = 0
    aggregate = 0
    ahead = 0
    ranks = 0
    q = 0.0d0
    do i = 1, n
        next(i) = head(nodes(i))
        head(nodes(i)) = i
    end do
    na = 0
    ! Keep all retained components of a node in the same aggregate.
    do i = 1, nn
        if (head(i) == 0 .or. aggregate(i) /= 0) cycle
        na = na + 1
        aggregate(i) = na
        group_size = 1
        row = head(i)
        do while (row /= 0 .and. group_size < 8)
            do p = level%a%row_indices(row), level%a%row_indices(row+1)-1
                other = nodes(level%a%column_indices(p))
                if (aggregate(other) /= 0 .or. &
                    level%a%values(p) == 0.0d0) cycle
                aggregate(other) = na
                group_size = group_size + 1
                if (group_size == 8) exit
            end do
            row = next(row)
        end do
    end do
    do i = 1, n
        k = aggregate(nodes(i))
        anext(i) = ahead(k)
        ahead(k) = i
    end do

    ! Reorthogonalization handles dependent rotations and partial nodes.
    offsets(1) = 1
    do k = 1, na
        m = 0
        row = ahead(k)
        do while (row /= 0)
            m = m + 1
            rows(m) = row
            row = anext(row)
        end do
        r = 0
        do j = 1, nm
            work(1:m) = modes(rows(1:m),j)
            original_norm = norm2(work(1:m))
            do pass = 1, 2
                do i = 1, r
                    projection = dot_product(q(rows(1:m),i), work(1:m))
                    work(1:m) = work(1:m) - projection*q(rows(1:m),i)
                end do
            end do
            residual_norm = norm2(work(1:m))
            if (r < m .and. residual_norm > &
                64.0d0*epsilon(1.0d0)*original_norm) then
                r = r + 1
                q(rows(1:m),r) = work(1:m)/residual_norm
            end if
        end do
        ranks(k) = r
        if (int(offsets(k),int64) + r > int(huge(n),int64)) return
        offsets(k+1) = offsets(k) + r
    end do
    nc = offsets(na+1)-1
    if (nc == 0) then
        flag = LA_CONVERGENCE_ERROR
        return
    end if
    allocate(coarse_modes(nc,nm), coarse_nodes(nc), stat=stat)
    if (stat /= 0) return
    coarse_modes = 0.0d0
    ! Preserve the candidate coefficients Q**T * B for the next level.
    do k = 1, na
        do i = 1, ranks(k)
            coarse_nodes(offsets(k)+i-1) = k
        end do
        row = ahead(k)
        do while (row /= 0)
            do i = 1, ranks(k)
                coarse_modes(offsets(k)+i-1,:) = &
                    coarse_modes(offsets(k)+i-1,:) + q(row,i)*modes(row,:)
            end do
            row = anext(row)
        end do
    end do
    deallocate(head, next, ahead, anext, rows, work)
    ! Omit exact zeros in the local bases to limit symbolic fill.
    total = 0
    do row = 1, n
        k = aggregate(nodes(row))
        row_count = count(q(row,1:ranks(k)) /= 0.0d0)
        if (int(total,int64) + row_count + 1_int64 > int(huge(n),int64)) return
        total = total + row_count
    end do
    tentative = create_empty_csr_matrix(n, nc, total)
    pos = 1
    do row = 1, n
        tentative%row_indices(row) = pos
        k = aggregate(nodes(row))
        do i = 1, ranks(k)
            if (q(row,i) == 0.0d0) cycle
            tentative%column_indices(pos) = offsets(k)+i-1
            tentative%values(pos) = q(row,i)
            pos = pos + 1
        end do
    end do
    tentative%row_indices(n+1) = pos
    deallocate(aggregate, ranks, offsets, q)
    ! P = (I - omega*D**(-1)*A)*T.
    call csr_matmul_checked(level%a, tentative, level%p, flag)
    if (flag /= LA_NO_ERROR) return
    allocate(slot(nc), source=0, stat=stat)
    if (stat /= 0) then
        flag = LA_OUT_OF_MEMORY_ERROR
        return
    end if
    do row = 1, n
        do p = level%p%row_indices(row), level%p%row_indices(row+1)-1
            slot(level%p%column_indices(p)) = p
            level%p%values(p) = -level%omega*level%inverse_diagonal(row) * &
                level%p%values(p)
        end do
        ! The positive diagonal guarantees that A*T contains every T entry.
        do p = tentative%row_indices(row), tentative%row_indices(row+1)-1
            pos = slot(tentative%column_indices(p))
            if (pos < level%p%row_indices(row) .or. &
                pos >= level%p%row_indices(row+1)) then
                flag = LA_INVALID_OPERATION_ERROR
                return
            end if
            level%p%values(pos) = level%p%values(pos) + tentative%values(p)
        end do
    end do
    flag = LA_NO_ERROR
end subroutine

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
        if (allocated(this%levels(i)%indexed%rows)) &
            n = n + size(this%levels(i)%indexed%rows,kind=int64) * &
                (storage_size(0)/8)
        if (allocated(this%levels(i)%indexed%columns)) &
            n = n + size(this%levels(i)%indexed%columns,kind=int64) * &
                (storage_size(0)/8)
        if (allocated(this%levels(i)%indexed%positions)) &
            n = n + size(this%levels(i)%indexed%positions,kind=int64) * &
                (storage_size(0)/8)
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
    !! nonfinite input terminate with ERROR STOP. Scatter restriction also
    !! terminates if its per-thread workspace cannot be allocated.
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
    select case (this%restriction)
    case (AMG_RESTRICTION_TRANSPOSE)
        call csr_apply(this%levels(level)%pt, residual, coarse_rhs)
    case (AMG_RESTRICTION_INDEXED)
        call indexed_restriction(this%levels(level), residual, coarse_rhs)
    case (AMG_RESTRICTION_SCATTER)
        call scatter_restriction(this%levels(level)%p, residual, coarse_rhs)
    case default
        error stop 'Invalid AMG restriction strategy'
    end select
    call vcycle(this, level+1, coarse_rhs, correction)
    call csr_apply(this%levels(level)%p, correction, work)
    x = x + work
    call csr_apply(this%levels(level)%a, x, work)
    x = x + this%levels(level)%omega * &
        this%levels(level)%inverse_diagonal * (b-work)
end subroutine

! ------------------------------------------------------------------------------
subroutine indexed_restriction(level, x, y)
    !! Apply P transpose using fine-row indices and references to P's values.
    type(amg_level), intent(in) :: level
        !! Level containing immutable interpolation and transpose indices.
    real(real64), intent(in), dimension(:) :: x
        !! Fine-level vector.
    real(real64), intent(out), dimension(:) :: y
        !! Coarse-level product; must not overlap X.
    integer :: i, entry, threads
    real(real64) :: value

    threads = min(omp_get_max_threads(), omp_get_thread_limit(), &
        max(1, size(level%indexed%positions)/parallel_nnz))
    if (threads > 1 .and. .not.omp_in_parallel()) then
        !$omp parallel do default(shared) private(i,entry,value) &
        !$omp schedule(static) num_threads(threads)
        do i = 1, size(y)
            value = 0.0d0
            do entry = level%indexed%rows(i), level%indexed%rows(i+1)-1
                value = value + &
                    level%p%values(level%indexed%positions(entry)) * &
                    x(level%indexed%columns(entry))
            end do
            y(i) = value
        end do
        !$omp end parallel do
    else
        do i = 1, size(y)
            value = 0.0d0
            do entry = level%indexed%rows(i), level%indexed%rows(i+1)-1
                value = value + &
                    level%p%values(level%indexed%positions(entry)) * &
                    x(level%indexed%columns(entry))
            end do
            y(i) = value
        end do
    end if
end subroutine

! ------------------------------------------------------------------------------
subroutine scatter_restriction(p, x, y)
    !! Apply P transpose using thread-private coarse vectors when parallel.
    !! Workspace allocation failure terminates with ERROR STOP.
    type(csr_matrix), intent(in) :: p
        !! Valid immutable interpolation matrix.
    real(real64), intent(in), dimension(:) :: x
        !! Fine-level vector.
    real(real64), intent(out), dimension(:) :: y
        !! Coarse-level product; must not overlap X.
    real(real64), allocatable, dimension(:,:) :: partial
    integer :: i, entry, j, worker, thread, threads, stat
    real(real64) :: value

    threads = min(omp_get_max_threads(), omp_get_thread_limit(), &
        max(1, size(p%values)/parallel_nnz))
    if (threads > 1 .and. .not.omp_in_parallel()) then
        if (int(size(y),int64) > huge(0_int64) / int(threads,int64) / &
            int(storage_size(0.0d0)/8,int64)) &
            error stop 'AMG restriction workspace exceeds capacity'
        allocate(partial(size(y),threads), source=0.0d0, stat=stat)
        if (stat /= 0) error stop 'AMG restriction workspace allocation failed'
        !$omp parallel default(shared) private(i,entry,j,worker,thread,value) &
        !$omp num_threads(threads)
        worker = omp_get_thread_num()+1
        !$omp do schedule(static)
        do i = 1, size(x)
            do entry = p%row_indices(i), p%row_indices(i+1)-1
                j = p%column_indices(entry)
                partial(j,worker) = partial(j,worker) + p%values(entry)*x(i)
            end do
        end do
        !$omp end do
        !$omp do schedule(static)
        do j = 1, size(y)
            value = 0.0d0
            do thread = 1, threads
                value = value + partial(j,thread)
            end do
            y(j) = value
        end do
        !$omp end do
        !$omp end parallel
    else
        y = 0.0d0
        do i = 1, size(x)
            do entry = p%row_indices(i), p%row_indices(i+1)-1
                j = p%column_indices(entry)
                y(j) = y(j) + p%values(entry)*x(i)
            end do
        end do
    end if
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
