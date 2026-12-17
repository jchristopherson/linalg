module linalg_sparse_kernels
    !! Native CSR and MSR kernels that replace the SPARSKIT routines formerly
    !! used by LINALG_SPARSE and LINALG_LU. Routines operate on raw arrays with
    !! 1-based pointers and assume the caller has validated the storage.
    use iso_fortran_env, only : real64, int64
    use omp_lib, only : omp_get_max_threads, omp_get_num_threads, omp_get_thread_limit, &
        omp_get_active_level, omp_get_max_active_levels
    use linalg_errors, only : LA_NO_ERROR, LA_OUT_OF_MEMORY_ERROR
    implicit none
    private
    public :: csr_find_entry
    public :: coo_to_csr_arrays
    public :: band_to_csr_arrays
    public :: csr_transpose_arrays
    public :: csr_diagonal_arrays
    public :: csr_product_arrays
    public :: csr_row_pointer_fits
    public :: csr_sum_arrays
    public :: csr_to_msr_arrays
    public :: msr_to_csr_arrays
    public :: ilut_factor_arrays
    public :: triangular_schedule
    public :: default_triangular_parallel_work
    public :: msr_schedule_arrays
    public :: msr_lu_solve_scheduled
    public :: sparse_lu_factors
    public :: sparse_lu_factor
    public :: sparse_lu_solve

    ! Empirical row and entry weights for amortizing a per-level team.
    integer, parameter :: omp_min_level_rows = 256
    integer, parameter :: default_triangular_parallel_work = 262144
        !! Default minimum estimated work for a parallel triangular level.
    integer, parameter :: omp_entry_work = 16

    type :: triangular_schedule
        !! Level sets for the forward and backward triangular solves of a
        !! combined MSR factor. Rows in one level depend only on rows in
        !! earlier levels, so each level can be processed in parallel.
        integer, allocatable, dimension(:) :: fwd_ptr
            !! Start of each forward level within FWD_ROWS; NLEV+1 entries.
        integer, allocatable, dimension(:) :: fwd_rows
            !! Row indices grouped by forward level, in ascending order.
        integer, allocatable, dimension(:) :: bwd_ptr
            !! Start of each backward level within BWD_ROWS; NLEV+1 entries.
        integer, allocatable, dimension(:) :: bwd_rows
            !! Row indices grouped by backward level, in ascending order.
        logical, allocatable, dimension(:) :: fwd_parallel, bwd_parallel
            !! Work-based eligibility derived from the factor structure, with
            !! one entry per level. Leave unallocated for manual schedules.
        integer :: min_parallel_work = default_triangular_parallel_work
            !! Threshold used to build eligibility or compute it on demand.
    end type

    type :: sparse_lu_factors
        !! Sparse LU factors of a square matrix satisfying P*A = L*U, where P
        !! is the row permutation chosen by pivoting. Both factors are indexed
        !! by pivot step, so row I of A corresponds to step PIVOT_STEP(I).
        integer :: n = 0
            !! The order of the factored matrix.
        integer, allocatable, dimension(:) :: pivot_step
            !! The pivot step at which each original row was eliminated.
        integer, allocatable, dimension(:) :: l_ptr
            !! Start of each column of L within L_ROWS and L_VALUES; N+1 entries.
            !! The first entry of each column is the implicit unit diagonal.
        integer, allocatable, dimension(:) :: l_rows
            !! The pivot step of each stored L entry.
        real(real64), allocatable, dimension(:) :: l_values
            !! The stored L entries, with each column's unit diagonal included.
        integer, allocatable, dimension(:) :: u_ptr
            !! Start of each column of U within U_ROWS and U_VALUES; N+1 entries.
        integer, allocatable, dimension(:) :: u_rows
            !! The pivot step of each stored U entry, all at or above the diagonal.
        real(real64), allocatable, dimension(:) :: u_values
            !! The stored U entries; the diagonal is the last entry of each column.
    end type
contains

! ------------------------------------------------------------------------------
pure subroutine csr_transpose_arrays(m, n, av, ac, ai, tv, tc, ti, flag)
    !! Computes the CSR storage of the transpose of an M-by-N CSR matrix using
    !! a counting pass. Columns of the transpose appear in ascending order.
    !! If FLAG is absent, allocation failure terminates with ERROR STOP.
    integer, intent(in) :: m
        !! Number of rows of the input matrix.
    integer, intent(in) :: n
        !! Number of columns of the input matrix.
    real(real64), intent(in) :: av(:)
        !! Input values.
    integer, intent(in) :: ac(:)
        !! Input column indices.
    integer, intent(in) :: ai(:)
        !! Input row pointers (M+1 entries).
    real(real64), allocatable, intent(out) :: tv(:)
        !! Transposed values.
    integer, allocatable, intent(out) :: tc(:)
        !! Transposed column indices (rows of the input).
    integer, allocatable, intent(out) :: ti(:)
        !! Transposed row pointers (N+1 entries).
    integer, optional, intent(out) :: flag
        !! LA_NO_ERROR or LA_OUT_OF_MEMORY_ERROR. On failure all output
        !! arrays are unallocated.

    integer :: i, j, p, nnz, stat
    integer, allocatable :: next(:)

    nnz = ai(m+1) - 1
    if (present(flag)) flag = LA_OUT_OF_MEMORY_ERROR
    if (n == huge(n)) then
        call csr_allocation_failure(tv, tc, ti, flag)
        return
    end if
    allocate(tv(nnz), tc(nnz), ti(n+1), next(n), stat=stat)
    if (stat /= 0) then
        call csr_allocation_failure(tv, tc, ti, flag)
        return
    end if
    ti = 0
    do p = 1, nnz
        ti(ac(p) + 1) = ti(ac(p) + 1) + 1
    end do
    ti(1) = 1
    do j = 2, n + 1
        ti(j) = ti(j) + ti(j-1)
    end do
    next = ti(1:n)
    do i = 1, m
        do p = ai(i), ai(i+1) - 1
            j = ac(p)
            tv(next(j)) = av(p)
            tc(next(j)) = i
            next(j) = next(j) + 1
        end do
    end do
    if (present(flag)) flag = LA_NO_ERROR
end subroutine

! ------------------------------------------------------------------------------
pure subroutine csr_diagonal_arrays(m, n, av, ac, ai, diag)
    !! Extracts the leading diagonal of a CSR matrix. Missing diagonal entries
    !! are returned as zero.
    integer, intent(in) :: m
        !! Number of rows.
    integer, intent(in) :: n
        !! Number of columns.
    real(real64), intent(in) :: av(:)
        !! Values.
    integer, intent(in) :: ac(:)
        !! Column indices.
    integer, intent(in) :: ai(:)
        !! Row pointers.
    real(real64), intent(out) :: diag(:)
        !! Diagonal entries, MIN(M,N) elements.

    integer :: i, p

    diag = 0.0d0
    do i = 1, min(m, n)
        do p = ai(i), ai(i+1) - 1
            if (ac(p) == i) then
                diag(i) = av(p)
                exit
            end if
        end do
    end do
end subroutine

! ------------------------------------------------------------------------------
pure subroutine csr_product_arrays(m, k, n, av, ac, ai, bv, bc, bi, &
    cv, cc, ci, flag, value_indices)
    !! Computes C = A*B for CSR matrices A (M-by-K) and B (K-by-N) using
    !! Gustavson's row-merge algorithm. A symbolic pass counts distinct
    !! columns exactly and checks the capacity of default-integer CSR pointers.
    !! If FLAG is absent, capacity or allocation failure causes ERROR STOP.
    integer, intent(in) :: m
        !! Rows of A.
    integer, intent(in) :: k
        !! Columns of A and rows of B.
    integer, intent(in) :: n
        !! Columns of B.
    real(real64), intent(in) :: av(:)
        !! Values of A.
    integer, intent(in) :: ac(:)
        !! Column indices of A.
    integer, intent(in) :: ai(:)
        !! Row pointers of A.
    real(real64), intent(in) :: bv(:)
        !! Values of B.
    integer, intent(in) :: bc(:)
        !! Column indices of B.
    integer, intent(in) :: bi(:)
        !! Row pointers of B.
    real(real64), allocatable, intent(out) :: cv(:)
        !! Values of C.
    integer, allocatable, intent(out) :: cc(:)
        !! Column indices of C.
    integer, allocatable, intent(out) :: ci(:)
        !! Row pointers of C (M+1 entries).
    integer, optional, intent(out) :: flag
        !! LA_NO_ERROR or LA_OUT_OF_MEMORY_ERROR. On failure all output
        !! arrays are unallocated.
    integer, optional, intent(in), dimension(:) :: value_indices
        !! When present, AV(VALUE_INDICES(P)) supplies A's Pth entry.
        !! Indices must be valid and cover all entries of A.

    integer :: i, p, q, idx, j, row_count, total, stat
    integer, allocatable :: marker(:), slot(:)
    real(real64) :: left_value

    if (present(flag)) flag = LA_OUT_OF_MEMORY_ERROR
    if (m == huge(m)) then
        call csr_allocation_failure(cv, cc, ci, flag)
        return
    end if
    allocate(ci(m+1), marker(n), stat=stat)
    if (stat /= 0) then
        call csr_allocation_failure(cv, cc, ci, flag)
        return
    end if
    marker = 0

    ! Symbolic pass: count the structural nonzeros in each row of C
    ci(1) = 1
    do i = 1, m
        row_count = 0
        do p = ai(i), ai(i+1) - 1
            do q = bi(ac(p)), bi(ac(p)+1) - 1
                j = bc(q)
                if (marker(j) /= i) then
                    marker(j) = i
                    row_count = row_count + 1
                end if
            end do
        end do
        if (.not.csr_row_pointer_fits(ci(i), row_count)) then
            call csr_allocation_failure(cv, cc, ci, flag)
            return
        end if
        ci(i+1) = ci(i) + row_count
    end do

    ! Numeric pass: accumulate values into the reserved positions
    total = ci(m+1) - 1
    allocate(cv(total), cc(total), slot(n), stat=stat)
    if (stat /= 0) then
        call csr_allocation_failure(cv, cc, ci, flag)
        return
    end if
    marker = 0
    do i = 1, m
        idx = ci(i)
        do p = ai(i), ai(i+1) - 1
            if (present(value_indices)) then
                left_value = av(value_indices(p))
            else
                left_value = av(p)
            end if
            do q = bi(ac(p)), bi(ac(p)+1) - 1
                j = bc(q)
                if (marker(j) /= i) then
                    marker(j) = i
                    slot(j) = idx
                    cc(idx) = j
                    cv(idx) = left_value * bv(q)
                    idx = idx + 1
                else
                    cv(slot(j)) = cv(slot(j)) + left_value * bv(q)
                end if
            end do
        end do
    end do
    if (present(flag)) flag = LA_NO_ERROR
end subroutine

! ------------------------------------------------------------------------------
pure subroutine csr_allocation_failure(values, columns, rows, flag)
    !! Release partial CSR output and report an allocation or capacity failure.
    real(real64), allocatable, intent(inout), dimension(:) :: values
        !! Partially allocated values.
    integer, allocatable, intent(inout), dimension(:) :: columns
        !! Partially allocated column indices.
    integer, allocatable, intent(inout), dimension(:) :: rows
        !! Partially allocated row pointers.
    integer, optional, intent(out) :: flag
        !! LA_OUT_OF_MEMORY_ERROR, or ERROR STOP if absent.
    if (allocated(values)) deallocate(values)
    if (allocated(columns)) deallocate(columns)
    if (allocated(rows)) deallocate(rows)
    if (present(flag)) then
        flag = LA_OUT_OF_MEMORY_ERROR
    else
        error stop 'CSR allocation or index capacity failure'
    end if
end subroutine

! ------------------------------------------------------------------------------
pure logical function csr_row_pointer_fits(pointer, count) result(fits)
    !! Check whether a positive CSR row pointer can advance by COUNT without
    !! exceeding the default-integer pointer capacity.
    integer, intent(in) :: pointer
        !! Current positive row pointer.
    integer, intent(in) :: count
        !! Nonnegative number of entries in the row.

    fits = int(count,int64) <= int(huge(pointer),int64) - int(pointer,int64)
end function

! ------------------------------------------------------------------------------
pure subroutine csr_sum_arrays(m, n, av, ac, ai, bv, bc, bi, s, cv, cc, ci)
    !! Computes C = A + S*B for CSR matrices of identical shape. The sparsity
    !! pattern is the structural union of A and B.
    integer, intent(in) :: m
        !! Number of rows.
    integer, intent(in) :: n
        !! Number of columns.
    real(real64), intent(in) :: av(:)
        !! Values of A.
    integer, intent(in) :: ac(:)
        !! Column indices of A.
    integer, intent(in) :: ai(:)
        !! Row pointers of A.
    real(real64), intent(in) :: bv(:)
        !! Values of B.
    integer, intent(in) :: bc(:)
        !! Column indices of B.
    integer, intent(in) :: bi(:)
        !! Row pointers of B.
    real(real64), intent(in) :: s
        !! Scale factor applied to B; use -1 for subtraction.
    real(real64), allocatable, intent(out) :: cv(:)
        !! Values of C.
    integer, allocatable, intent(out) :: cc(:)
        !! Column indices of C.
    integer, allocatable, intent(out) :: ci(:)
        !! Row pointers of C (M+1 entries).

    integer :: i, p, q, idx, j, row_count, total
    integer, allocatable :: marker(:), slot(:)

    allocate(ci(m+1), marker(n), slot(n), source = 0)

    ! Symbolic pass: count the union of the row patterns
    ci(1) = 1
    do i = 1, m
        row_count = 0
        do p = ai(i), ai(i+1) - 1
            marker(ac(p)) = i
            row_count = row_count + 1
        end do
        do q = bi(i), bi(i+1) - 1
            if (marker(bc(q)) /= i) then
                marker(bc(q)) = i
                row_count = row_count + 1
            end if
        end do
        ci(i+1) = ci(i) + row_count
    end do

    ! Numeric pass: A entries first, then the B entries not already present
    total = ci(m+1) - 1
    allocate(cv(total), source = 0.0d0)
    allocate(cc(total), source = 0)
    marker = 0
    do i = 1, m
        idx = ci(i)
        do p = ai(i), ai(i+1) - 1
            j = ac(p)
            marker(j) = i
            slot(j) = idx
            cc(idx) = j
            cv(idx) = av(p)
            idx = idx + 1
        end do
        do q = bi(i), bi(i+1) - 1
            j = bc(q)
            if (marker(j) /= i) then
                marker(j) = i
                slot(j) = idx
                cc(idx) = j
                cv(idx) = s * bv(q)
                idx = idx + 1
            else
                cv(slot(j)) = cv(slot(j)) + s * bv(q)
            end if
        end do
    end do
end subroutine

! ------------------------------------------------------------------------------
pure function csr_find_entry(i, j, ac, ai, sorted) result(k)
    !! Returns the storage index of entry (I,J) in a CSR matrix, or zero when
    !! the entry is not stored. A binary search is used when the column
    !! indices of each row are sorted; otherwise the row is scanned linearly.
    integer, intent(in) :: i
        !! Row index of the entry.
    integer, intent(in) :: j
        !! Column index of the entry.
    integer, intent(in) :: ac(:)
        !! Column indices.
    integer, intent(in) :: ai(:)
        !! Row pointers.
    logical, intent(in) :: sorted
        !! True when the column indices in each row are in ascending order.
    integer :: k
        !! Storage index of the entry, or zero if it is not stored.

    integer :: lo, hi, mid, p

    k = 0
    if (sorted) then
        lo = ai(i)
        hi = ai(i+1) - 1
        do while (lo <= hi)
            mid = (lo + hi) / 2
            if (ac(mid) == j) then
                k = mid
                return
            end if
            if (ac(mid) < j) then
                lo = mid + 1
            else
                hi = mid - 1
            end if
        end do
    else
        do p = ai(i), ai(i+1) - 1
            if (ac(p) == j) then
                k = p
                return
            end if
        end do
    end if
end function

! ------------------------------------------------------------------------------
pure subroutine coo_to_csr_arrays(m, rows, cols, vals, cv, cc, ci)
    !! Converts coordinate (triplet) storage to CSR storage using a counting
    !! pass. Repeated (row, column) pairs are kept as separate entries. Column
    !! indices are sorted within each row by insertion sort, which suits the
    !! short rows typical of finite element matrices.
    integer, intent(in) :: m
        !! Number of rows.
    integer, intent(in) :: rows(:)
        !! Row index of each entry.
    integer, intent(in) :: cols(:)
        !! Column index of each entry.
    real(real64), intent(in) :: vals(:)
        !! Value of each entry.
    real(real64), allocatable, intent(out) :: cv(:)
        !! CSR values.
    integer, allocatable, intent(out) :: cc(:)
        !! CSR column indices.
    integer, allocatable, intent(out) :: ci(:)
        !! CSR row pointers (M+1 entries).

    integer :: i, k, p, row, nnz, tmp_c
    integer, allocatable :: next(:)
    real(real64) :: tmp_v

    nnz = size(rows)
    allocate(cv(nnz), source = 0.0d0)
    allocate(cc(nnz), source = 0)
    allocate(ci(m+1), next(m), source = 0)

    ! Count the entries in each row, stored one slot past the row index
    do p = 1, nnz
        ci(rows(p) + 1) = ci(rows(p) + 1) + 1
    end do
    ci(1) = 1
    do i = 2, m + 1
        ci(i) = ci(i) + ci(i-1)
    end do

    ! Scatter the entries into their rows
    next = ci(1:m)
    do p = 1, nnz
        row = rows(p)
        k = next(row)
        cv(k) = vals(p)
        cc(k) = cols(p)
        next(row) = k + 1
    end do

    ! Sort the column indices within each row
    do row = 1, m
        do k = ci(row) + 1, ci(row+1) - 1
            tmp_c = cc(k)
            tmp_v = cv(k)
            p = k - 1
            do
                if (p < ci(row)) exit
                if (cc(p) <= tmp_c) exit
                cc(p+1) = cc(p)
                cv(p+1) = cv(p)
                p = p - 1
            end do
            cc(p+1) = tmp_c
            cv(p+1) = tmp_v
        end do
    end do
end subroutine

! ------------------------------------------------------------------------------
pure subroutine band_to_csr_arrays(m, n, ml, mu, band, cv, cc, ci)
    !! Converts a banded matrix stored in LINPACK band format to CSR storage.
    !! Element (i,j) of the matrix is held in BAND(MU+1+i-j, j). Entries equal
    !! to zero are not stored.
    integer, intent(in) :: m
        !! Number of rows.
    integer, intent(in) :: n
        !! Number of columns.
    integer, intent(in) :: ml
        !! Number of sub-diagonals.
    integer, intent(in) :: mu
        !! Number of super-diagonals.
    real(real64), intent(in) :: band(:,:)
        !! Banded values, with ML+MU+1 rows and N columns.
    real(real64), allocatable, intent(out) :: cv(:)
        !! CSR values.
    integer, allocatable, intent(out) :: cc(:)
        !! CSR column indices.
    integer, allocatable, intent(out) :: ci(:)
        !! CSR row pointers (M+1 entries).

    integer :: i, j, r, nnz
    real(real64), allocatable :: tv(:)
    integer, allocatable :: tc(:)

    ! The band holds at most one entry per stored position
    allocate(tv(size(band)), source = 0.0d0)
    allocate(tc(size(band)), source = 0)
    allocate(ci(m+1), source = 1)

    nnz = 0
    do i = 1, m
        do j = max(1, i - ml), min(n, i + mu)
            r = mu + 1 + i - j
            if (band(r,j) == 0.0d0) cycle
            nnz = nnz + 1
            tv(nnz) = band(r,j)
            tc(nnz) = j
        end do
        ci(i+1) = nnz + 1
    end do
    cv = tv(1:nnz)
    cc = tc(1:nnz)
end subroutine

! ------------------------------------------------------------------------------
pure subroutine csr_to_msr_arrays(m, n, av, ac, ai, mv, mi)
    !! Converts CSR storage to MSR storage. The diagonal of row I is stored in
    !! MV(I) for I <= MIN(M,N), missing diagonals are zero, and the strict
    !! off-diagonal entries follow pointer MI(1) = M+2.
    integer, intent(in) :: m
        !! Number of rows.
    integer, intent(in) :: n
        !! Number of columns.
    real(real64), intent(in) :: av(:)
        !! CSR values.
    integer, intent(in) :: ac(:)
        !! CSR column indices.
    integer, intent(in) :: ai(:)
        !! CSR row pointers.
    real(real64), allocatable, intent(out) :: mv(:)
        !! MSR values; unused slots are zero.
    integer, allocatable, intent(out) :: mi(:)
        !! MSR pointers and off-diagonal column indices.

    integer :: i, p, pos, ndiag, nelem

    ndiag = 0
    do i = 1, min(m, n)
        do p = ai(i), ai(i+1) - 1
            if (ac(p) == i) ndiag = ndiag + 1
        end do
    end do
    nelem = m + 1 + (ai(m+1) - 1) - ndiag
    allocate(mv(nelem), source = 0.0d0)
    allocate(mi(nelem), source = 0)

    pos = m + 2
    do i = 1, m
        mi(i) = pos
        do p = ai(i), ai(i+1) - 1
            if (ac(p) == i .and. i <= min(m, n)) then
                mv(i) = av(p)
            else
                mi(pos) = ac(p)
                mv(pos) = av(p)
                pos = pos + 1
            end if
        end do
    end do
    mi(m+1) = pos
end subroutine

! ------------------------------------------------------------------------------
pure subroutine msr_to_csr_arrays(m, n, mv, mi, cv, cc, ci)
    !! Converts MSR storage to CSR storage. Diagonal entries that are exactly
    !! zero are omitted, so the result stores only structural nonzeros.
    integer, intent(in) :: m
        !! Number of rows.
    integer, intent(in) :: n
        !! Number of columns.
    real(real64), intent(in) :: mv(:)
        !! MSR values.
    integer, intent(in) :: mi(:)
        !! MSR pointers and off-diagonal column indices.
    real(real64), allocatable, intent(out) :: cv(:)
        !! CSR values.
    integer, allocatable, intent(out) :: cc(:)
        !! CSR column indices.
    integer, allocatable, intent(out) :: ci(:)
        !! CSR row pointers (M+1 entries).

    integer :: i, p, idx, total

    allocate(ci(m+1), source = 0)
    ci(1) = 1
    do i = 1, m
        total = mi(i+1) - mi(i)
        if (i <= min(m, n)) then
            if (mv(i) /= 0.0d0) total = total + 1
        end if
        ci(i+1) = ci(i) + total
    end do

    total = ci(m+1) - 1
    allocate(cv(total), source = 0.0d0)
    allocate(cc(total), source = 0)
    do i = 1, m
        idx = ci(i)
        if (i <= min(m, n)) then
            if (mv(i) /= 0.0d0) then
                cc(idx) = i
                cv(idx) = mv(i)
                idx = idx + 1
            end if
        end if
        do p = mi(i), mi(i+1) - 1
            cc(idx) = mi(p)
            cv(idx) = mv(p)
            idx = idx + 1
        end do
    end do
end subroutine

! ------------------------------------------------------------------------------
pure subroutine ilut_factor_arrays(n, ac, jc, ic, lfil, droptol, lu_val, &
    lu_ind, ju, ierr)
    !! Computes incomplete LU factors with dual dropping (ILUT) of a square
    !! CSR matrix. The factors are returned in combined MSR form: LU_VAL(I)
    !! holds the inverse of the U pivot of row I, LU_IND(1:N+1) are row
    !! pointers starting at N+2, each row stores strict lower entries followed
    !! by strict upper entries, and JU(I) is the first upper entry of row I.
    integer, intent(in) :: n
        !! Order of the square matrix.
    real(real64), intent(in) :: ac(:)
        !! CSR values of A.
    integer, intent(in) :: jc(:)
        !! CSR column indices of A.
    integer, intent(in) :: ic(:)
        !! CSR row pointers of A (N+1 entries).
    integer, intent(in) :: lfil
        !! Maximum number of retained entries per row in L and in U, >= 1.
    real(real64), intent(in) :: droptol
        !! Nonnegative drop tolerance. Multipliers with magnitude at or below
        !! this value are skipped, and U entries at or below DROPTOL times the
        !! average row magnitude are dropped.
    real(real64), allocatable, intent(out) :: lu_val(:)
        !! Combined MSR values with N+1+NNZ_LU entries.
    integer, allocatable, intent(out) :: lu_ind(:)
        !! Combined MSR pointers and column indices, same size as LU_VAL.
    integer, allocatable, intent(out) :: ju(:)
        !! Start of the strict upper part of each row.
    integer, intent(out) :: ierr
        !! Zero on success; -5 for a zero row; I > 0 for a zero pivot at row I.

    integer :: i, p, j, k, q, e, ntot, npat, nlc, nuc, hsize, nz
    integer :: capacity
    real(real64) :: tnorm, fact, dval
    real(real64), allocatable :: w(:), dinv(:), lv(:), uv(:), sv(:)
    integer, allocatable :: mark(:), pattern(:), heap(:), lc(:), uc(:)
    integer, allocatable :: lstart(:), ustart(:), sc(:)

    allocate(w(n), dinv(n), source = 0.0d0)
    allocate(lv(n), uv(n), source = 0.0d0)
    allocate(mark(n), pattern(n), heap(n), lc(n), uc(n), source = 0)
    allocate(lstart(n+1), ustart(n), ju(n), source = 0)
    capacity = max(1, size(ac) + n)
    allocate(sv(capacity), source = 0.0d0)
    allocate(sc(capacity), source = 0)

    ierr = 0
    ntot = 0
    lstart(1) = 1
    do i = 1, n
        ! Load row I and seed the heap with its columns left of the diagonal
        npat = 0
        hsize = 0
        tnorm = 0.0d0
        nz = ic(i+1) - ic(i)
        do p = ic(i), ic(i+1) - 1
            j = jc(p)
            w(j) = ac(p)
            mark(j) = i
            npat = npat + 1
            pattern(npat) = j
            tnorm = tnorm + abs(ac(p))
            if (j < i) call heap_push(heap, hsize, j)
        end do
        if (nz < 1 .or. tnorm == 0.0d0) then
            ierr = -5
            return
        end if
        tnorm = tnorm / nz

        ! Eliminate against previous rows in ascending column order
        nlc = 0
        do while (hsize > 0)
            call heap_pop(heap, hsize, k)
            fact = w(k) * dinv(k)
            if (abs(fact) <= droptol) cycle
            nlc = nlc + 1
            lc(nlc) = k
            lv(nlc) = fact
            do q = ustart(k), lstart(k+1) - 1
                j = sc(q)
                w(j) = w(j) - fact * sv(q)
                if (mark(j) /= i) then
                    mark(j) = i
                    npat = npat + 1
                    pattern(npat) = j
                    if (j < i) call heap_push(heap, hsize, j)
                end if
            end do
        end do

        ! The pivot must be nonzero
        dval = w(i)
        if (dval == 0.0d0) then
            ierr = i
            return
        end if
        dinv(i) = 1.0d0 / dval

        ! Gather the U candidates and apply the dual dropping rules
        nuc = 0
        do p = 1, npat
            j = pattern(p)
            if (j > i) then
                if (abs(w(j)) > droptol * tnorm) then
                    nuc = nuc + 1
                    uc(nuc) = j
                    uv(nuc) = w(j)
                end if
            end if
        end do
        call retain_largest(lc, lv, nlc, lfil)
        call retain_largest(uc, uv, nuc, lfil)

        ! Append the retained row to the growing factor storage
        call reserve_store(sc, sv, ntot + nlc + nuc)
        do k = 1, nlc
            ntot = ntot + 1
            sc(ntot) = lc(k)
            sv(ntot) = lv(k)
        end do
        ustart(i) = ntot + 1
        do k = 1, nuc
            ntot = ntot + 1
            sc(ntot) = uc(k)
            sv(ntot) = uv(k)
        end do
        lstart(i+1) = ntot + 1

        ! Reset the working row
        do p = 1, npat
            w(pattern(p)) = 0.0d0
        end do
    end do

    ! Assemble the combined MSR factors
    allocate(lu_ind(n+1+ntot), source = 0)
    allocate(lu_val(n+1+ntot), source = 0.0d0)
    do i = 1, n
        lu_ind(i) = n + 1 + lstart(i)
        ju(i) = n + 1 + ustart(i)
        lu_val(i) = dinv(i)
    end do
    lu_ind(n+1) = n + 1 + lstart(n+1)
    do e = 1, ntot
        lu_ind(n+1+e) = sc(e)
        lu_val(n+1+e) = sv(e)
    end do
end subroutine

! ------------------------------------------------------------------------------
pure subroutine msr_schedule_arrays(n, lu_ind, ju, sched, min_parallel_work)
    !! Builds the level sets used by MSR_LU_SOLVE_SCHEDULED from the combined
    !! MSR layout. A row's forward level is one more than the largest level of
    !! its strict-lower columns; its backward level is one more than the largest
    !! level of its strict-upper columns, taken in reverse row order.
    integer, intent(in) :: n
        !! Order of the factors.
    integer, intent(in) :: lu_ind(:)
        !! Combined MSR pointers and column indices.
    integer, intent(in) :: ju(:)
        !! Start of the strict upper part of each row.
    type(triangular_schedule), intent(out) :: sched
        !! Level sets for the forward and backward solves.
    integer, intent(in), optional :: min_parallel_work
        !! Nonnegative minimum estimated work for parallel levels. Defaults to
        !! DEFAULT_TRIANGULAR_PARALLEL_WORK; zero disables the work threshold.

    integer :: i, k, lev
    integer, allocatable, dimension(:) :: fl, bl

    if (present(min_parallel_work)) then
        if (min_parallel_work < 0) error stop 'Negative triangular parallel work threshold'
        sched%min_parallel_work = min_parallel_work
    end if
    allocate(fl(n), bl(n))

    ! Forward levels depend on earlier rows, so scan in ascending order
    do i = 1, n
        lev = 0
        do k = lu_ind(i), ju(i) - 1
            lev = max(lev, fl(lu_ind(k)))
        end do
        fl(i) = lev + 1
    end do

    ! Backward levels depend on later rows, so scan in descending order
    do i = n, 1, -1
        lev = 0
        do k = ju(i), lu_ind(i+1) - 1
            lev = max(lev, bl(lu_ind(k)))
        end do
        bl(i) = lev + 1
    end do

    call group_by_level(fl, sched%fwd_ptr, sched%fwd_rows)
    call group_by_level(bl, sched%bwd_ptr, sched%bwd_rows)
    allocate(sched%fwd_parallel(size(sched%fwd_ptr)-1), sched%bwd_parallel(size(sched%bwd_ptr)-1))
    do lev = 1, size(sched%fwd_parallel)
        sched%fwd_parallel(lev) = level_has_parallel_work(sched%fwd_ptr(lev), sched%fwd_ptr(lev+1), &
            sched%fwd_rows, lu_ind, ju, .true., sched%min_parallel_work)
    end do
    do lev = 1, size(sched%bwd_parallel)
        sched%bwd_parallel(lev) = level_has_parallel_work(sched%bwd_ptr(lev), sched%bwd_ptr(lev+1), &
            sched%bwd_rows, lu_ind, ju, .false., sched%min_parallel_work)
    end do
end subroutine

! ------------------------------------------------------------------------------
pure logical function level_has_parallel_work(first, last, rows, lu_ind, ju, forward, min_parallel_work) result(enough)
    integer, intent(in) :: first, last, rows(:), lu_ind(:), ju(:), min_parallel_work
    logical, intent(in) :: forward
    integer :: p, i, work, row_work

    enough = .false.
    work = last - first
    if (work < omp_min_level_rows) return
    if (work >= min_parallel_work) then
        enough = .true.
        return
    end if
    do p = first, last - 1
        i = rows(p)
        if (forward) then
            row_work = ju(i) - lu_ind(i)
        else
            row_work = lu_ind(i+1) - ju(i)
        end if
        ! Round up without overflowing for thresholds near HUGE(0).
        if (row_work >= (min_parallel_work - work - 1) / omp_entry_work + 1) then
            enough = .true.
            return
        end if
        work = work + omp_entry_work * row_work
    end do
end function

! ------------------------------------------------------------------------------
subroutine msr_lu_solve_scheduled(n, rhs, sol, lu_val, lu_ind, ju, sched)
    !! Solves (L*U)*X = RHS by sweeping the MSR factors, but processes each level
    !! of SCHED in parallel when it has enough rows and work. Levels bypass
    !! OpenMP regions when runtime settings prohibit nested or multi-threaded
    !! teams. Actual team size remains subject to the OpenMP runtime. Results
    !! match the serial solve.
    integer, intent(in) :: n
        !! Order of the factors.
    real(real64), intent(in) :: rhs(:)
        !! Right-hand side, N elements.
    real(real64), intent(out) :: sol(:)
        !! Solution, N elements. Must not alias RHS.
    real(real64), intent(in) :: lu_val(:)
        !! Combined MSR values.
    integer, intent(in) :: lu_ind(:)
        !! Combined MSR pointers and column indices.
    integer, intent(in) :: ju(:)
        !! Start of the strict upper part of each row.
    type(triangular_schedule), intent(in) :: sched
        !! Level sets from MSR_SCHEDULE_ARRAYS for these factors.

    integer :: l, p, i, k
    logical :: parallel_enabled, run_parallel, have_fwd_parallel, have_bwd_parallel
    real(real64) :: s

    if (sched%min_parallel_work < 0) error stop 'Negative triangular parallel work threshold'
    parallel_enabled = omp_get_max_threads() > 1 .and. omp_get_thread_limit() > omp_get_num_threads() .and. &
        omp_get_active_level() < omp_get_max_active_levels()
    have_fwd_parallel = .false.
    have_bwd_parallel = .false.
    if (allocated(sched%fwd_parallel)) have_fwd_parallel = size(sched%fwd_parallel) == size(sched%fwd_ptr) - 1
    if (allocated(sched%bwd_parallel)) have_bwd_parallel = size(sched%bwd_parallel) == size(sched%bwd_ptr) - 1

    ! Forward substitution, one level at a time
    do l = 1, size(sched%fwd_ptr) - 1
        run_parallel = .false.
        if (parallel_enabled) then
            if (have_fwd_parallel) then
                run_parallel = sched%fwd_parallel(l)
            else
                run_parallel = level_has_parallel_work(sched%fwd_ptr(l), sched%fwd_ptr(l+1), &
                    sched%fwd_rows, lu_ind, ju, .true., sched%min_parallel_work)
            end if
        end if
        if (run_parallel) then
            !$omp parallel do default(shared) private(p, i, k, s) schedule(static)
            do p = sched%fwd_ptr(l), sched%fwd_ptr(l+1) - 1
                i = sched%fwd_rows(p)
                s = rhs(i)
                do k = lu_ind(i), ju(i) - 1
                    s = s - lu_val(k) * sol(lu_ind(k))
                end do
                sol(i) = s
            end do
            !$omp end parallel do
        else
            do p = sched%fwd_ptr(l), sched%fwd_ptr(l+1) - 1
                i = sched%fwd_rows(p)
                s = rhs(i)
                do k = lu_ind(i), ju(i) - 1
                    s = s - lu_val(k) * sol(lu_ind(k))
                end do
                sol(i) = s
            end do
        end if
    end do

    ! Backward substitution, one level at a time
    do l = 1, size(sched%bwd_ptr) - 1
        run_parallel = .false.
        if (parallel_enabled) then
            if (have_bwd_parallel) then
                run_parallel = sched%bwd_parallel(l)
            else
                run_parallel = level_has_parallel_work(sched%bwd_ptr(l), sched%bwd_ptr(l+1), &
                    sched%bwd_rows, lu_ind, ju, .false., sched%min_parallel_work)
            end if
        end if
        if (run_parallel) then
            !$omp parallel do default(shared) private(p, i, k, s) schedule(static)
            do p = sched%bwd_ptr(l), sched%bwd_ptr(l+1) - 1
                i = sched%bwd_rows(p)
                s = sol(i)
                do k = ju(i), lu_ind(i+1) - 1
                    s = s - lu_val(k) * sol(lu_ind(k))
                end do
                sol(i) = s * lu_val(i)
            end do
            !$omp end parallel do
        else
            do p = sched%bwd_ptr(l), sched%bwd_ptr(l+1) - 1
                i = sched%bwd_rows(p)
                s = sol(i)
                do k = ju(i), lu_ind(i+1) - 1
                    s = s - lu_val(k) * sol(lu_ind(k))
                end do
                sol(i) = s * lu_val(i)
            end do
        end if
    end do
end subroutine

! ------------------------------------------------------------------------------
pure subroutine group_by_level(level, ptr, rows)
    !! Groups row indices by level with a counting sort. Rows keep ascending
    !! order within each level. Levels are numbered from one.
    integer, intent(in) :: level(:)
        !! Level of each row, at least one.
    integer, allocatable, intent(out) :: ptr(:)
        !! Start of each level within ROWS; NLEV+1 entries.
    integer, allocatable, intent(out) :: rows(:)
        !! Row indices grouped by level.

    integer :: i, l, nlev
    integer, allocatable, dimension(:) :: fill

    nlev = maxval(level)
    allocate(ptr(nlev + 1), fill(nlev), rows(size(level)), source = 0)

    ! Count the rows in each level, then convert counts to starting offsets
    do i = 1, size(level)
        ptr(level(i) + 1) = ptr(level(i) + 1) + 1
    end do
    ptr(1) = 1
    do l = 1, nlev
        ptr(l+1) = ptr(l+1) + ptr(l)
    end do

    ! Place each row at the next free slot of its level
    fill = ptr(1:nlev)
    do i = 1, size(level)
        l = level(i)
        rows(fill(l)) = i
        fill(l) = fill(l) + 1
    end do
end subroutine

! ******************************************************************************
! PRIVATE HELPERS
! ------------------------------------------------------------------------------
pure subroutine retain_largest(cols, vals, count, lfil)
    !! Keeps at most LFIL entries of largest magnitude, then sorts the retained
    !! entries by ascending column index.
    integer, intent(inout) :: cols(:)
        !! Candidate column indices, reordered in place.
    real(real64), intent(inout) :: vals(:)
        !! Candidate values, reordered with COLS.
    integer, intent(inout) :: count
        !! Number of candidates on input; retained entries on output.
    integer, intent(in) :: lfil
        !! Maximum number of entries to retain.

    integer :: k
    integer, allocatable :: perm(:), tc(:)
    real(real64), allocatable :: key(:), tv(:)

    if (count > lfil) then
        allocate(key(count), perm(count), tc(lfil), tv(lfil))
        key = -abs(vals(:count))
        perm = [(k, k = 1, count)]
        call heapsort_perm(key, perm)
        tc = cols(perm(:lfil))
        tv = vals(perm(:lfil))
        cols(:lfil) = tc
        vals(:lfil) = tv
        count = lfil
        deallocate(key, perm, tc, tv)
    end if
    if (count > 1) then
        allocate(key(count), perm(count), tc(count), tv(count))
        key = real(cols(:count), real64)
        perm = [(k, k = 1, count)]
        call heapsort_perm(key, perm)
        tc = cols(perm)
        tv = vals(perm)
        cols(:count) = tc
        vals(:count) = tv
    end if
end subroutine

! ------------------------------------------------------------------------------
pure subroutine heapsort_perm(key, perm)
    !! Sorts PERM so that KEY(PERM(:)) is ascending, using heapsort.
    real(real64), intent(in) :: key(:)
        !! Sort keys indexed by the values in PERM.
    integer, intent(inout) :: perm(:)
        !! Permutation to sort in place.

    integer :: start, last, tmp, m

    m = size(perm)
    do start = m / 2, 1, -1
        call sift_down(key, perm, start, m)
    end do
    do last = m, 2, -1
        tmp = perm(1)
        perm(1) = perm(last)
        perm(last) = tmp
        call sift_down(key, perm, 1, last - 1)
    end do
end subroutine

! ------------------------------------------------------------------------------
pure subroutine sift_down(key, perm, root, last)
    !! Restores the max-heap property below ROOT for heapsort.
    real(real64), intent(in) :: key(:)
        !! Sort keys.
    integer, intent(inout) :: perm(:)
        !! Heap stored in PERM.
    integer, intent(in) :: root
        !! Heap position to sift.
    integer, intent(in) :: last
        !! Last valid heap position.

    integer :: r, c, tmp

    r = root
    do
        c = 2 * r
        if (c > last) exit
        if (c < last) then
            if (key(perm(c+1)) > key(perm(c))) c = c + 1
        end if
        if (key(perm(r)) >= key(perm(c))) exit
        tmp = perm(r)
        perm(r) = perm(c)
        perm(c) = tmp
        r = c
    end do
end subroutine

! ------------------------------------------------------------------------------
pure subroutine heap_push(heap, hsize, value)
    !! Inserts VALUE into a min-heap of integers.
    integer, intent(inout) :: heap(:)
        !! Heap storage.
    integer, intent(inout) :: hsize
        !! Current heap size, incremented on return.
    integer, intent(in) :: value
        !! Value to insert.

    integer :: c, parent, tmp

    hsize = hsize + 1
    heap(hsize) = value
    c = hsize
    do while (c > 1)
        parent = c / 2
        if (heap(parent) <= heap(c)) exit
        tmp = heap(parent)
        heap(parent) = heap(c)
        heap(c) = tmp
        c = parent
    end do
end subroutine

! ------------------------------------------------------------------------------
pure subroutine heap_pop(heap, hsize, top)
    !! Removes and returns the smallest value of a min-heap of integers.
    integer, intent(inout) :: heap(:)
        !! Heap storage.
    integer, intent(inout) :: hsize
        !! Current heap size, decremented on return.
    integer, intent(out) :: top
        !! Smallest value on entry.

    integer :: r, c, tmp

    top = heap(1)
    heap(1) = heap(hsize)
    hsize = hsize - 1
    r = 1
    do
        c = 2 * r
        if (c > hsize) exit
        if (c < hsize) then
            if (heap(c+1) < heap(c)) c = c + 1
        end if
        if (heap(r) <= heap(c)) exit
        tmp = heap(r)
        heap(r) = heap(c)
        heap(c) = tmp
        r = c
    end do
end subroutine

! ------------------------------------------------------------------------------
pure subroutine reserve_store(sc, sv, needed)
    !! Grows the paired column and value storage to hold NEEDED entries.
    integer, allocatable, intent(inout) :: sc(:)
        !! Column storage.
    real(real64), allocatable, intent(inout) :: sv(:)
        !! Value storage.
    integer, intent(in) :: needed
        !! Required number of entries.

    integer :: cap
    integer, allocatable :: tc(:)
    real(real64), allocatable :: tv(:)

    cap = size(sc)
    if (needed <= cap) return
    if (cap > huge(cap)/2) then
        cap = needed
    else
        cap = max(needed, 2 * cap)
    end if
    allocate(tc(cap), source = 0)
    allocate(tv(cap), source = 0.0d0)
    tc(:size(sc)) = sc
    tv(:size(sv)) = sv
    call move_alloc(tc, sc)
    call move_alloc(tv, sv)
end subroutine

! ------------------------------------------------------------------------------
pure subroutine sparse_lu_factor(n, av, ac, ai, pivot_tol, factors, flag)
    !! Factors a square CSR matrix with left-looking (Gilbert-Peierls) sparse
    !! LU and threshold partial pivoting. Each column is formed by a sparse
    !! triangular solve against the L columns already computed. A depth-first
    !! search finds that solve's nonzero pattern, so the work follows the true
    !! fill rather than N^2. Columns are taken in their natural order, so
    !! fill depends on how the matrix is ordered.
    integer, intent(in) :: n
        !! The order of the square matrix.
    real(real64), intent(in), dimension(:) :: av
        !! The nonzero values of the CSR matrix.
    integer, intent(in), dimension(:) :: ac
        !! The column index of each nonzero value.
    integer, intent(in), dimension(:) :: ai
        !! The N+1 row pointers of the CSR matrix.
    real(real64), intent(in) :: pivot_tol
        !! Threshold in (0,1]. The diagonal is accepted as the pivot when its
        !! magnitude is at least PIVOT_TOL times the largest candidate; 1
        !! gives full partial pivoting.
    type(sparse_lu_factors), intent(out) :: factors
        !! The computed factors, valid when FLAG is zero.
    integer, intent(out) :: flag
        !! Zero on success; a positive pivot step indicates a singular
        !! matrix, and -1 indicates sparse index capacity was exceeded.

    ! Local Variables
    integer :: k, p, q, i, j, jp, t, top, head, child, nzl, nzu, pivot_row, nnz, cap
    integer, allocatable, dimension(:) :: cp, cr, next, pinv, xi, stack, pstack, &
        mark, lr, ur
    real(real64), allocatable, dimension(:) :: cv, x, lv, uv
    real(real64) :: amax, pivot

    ! Initialization
    flag = 0
    nnz = ai(n+1) - 1

    ! Transpose to column storage, since left-looking elimination reads columns.
    ! Row indices within each column come out ascending.
    allocate(cp(n+1), source = 0)
    allocate(cr(nnz), source = 0)
    allocate(cv(nnz), source = 0.0d0)
    allocate(next(n), source = 0)
    do p = 1, nnz
        cp(ac(p) + 1) = cp(ac(p) + 1) + 1
    end do
    cp(1) = 1
    do j = 1, n
        cp(j+1) = cp(j+1) + cp(j)
    end do
    next = cp(1:n)
    do i = 1, n
        do p = ai(i), ai(i+1) - 1
            j = ac(p)
            q = next(j)
            cr(q) = i
            cv(q) = av(p)
            next(j) = q + 1
        end do
    end do

    ! Work arrays. PINV maps each original row to its pivot step, or zero
    ! while the row is unpivoted. X is the dense work vector for one column.
    allocate(pinv(n), xi(n), stack(n), pstack(n), mark(n), source = 0)
    allocate(x(n), source = 0.0d0)
    allocate(factors%l_ptr(n+1), factors%u_ptr(n+1), source = 0)
    if (int(nnz,int64) + int(n,int64) + 1 > int(huge(cap),int64)) then
        flag = -1
        return
    end if
    cap = nnz + n + 1
    allocate(lr(cap), ur(cap), source = 0)
    allocate(lv(cap), uv(cap), source = 0.0d0)
    nzl = 0
    nzu = 0

    do k = 1, n
        factors%l_ptr(k) = nzl + 1
        factors%u_ptr(k) = nzu + 1
        ! A column adds at most N+1 entries to each factor
        if (int(max(nzl,nzu),int64) + int(n,int64) + 1 > &
            int(huge(cap),int64)) then
            flag = -1
            return
        end if
        call reserve_store(lr, lv, nzl + n + 1)
        call reserve_store(ur, uv, nzu + n + 1)

        ! Symbolic phase. A depth-first search from each nonzero of column K
        ! through the computed L columns yields the reach in XI(TOP:N), in
        ! topological order. Marks equal to K flag nodes already visited.
        top = n + 1
        do p = cp(k), cp(k+1) - 1
            i = cr(p)
            if (mark(i) == k) cycle
            mark(i) = k
            head = 1
            stack(1) = i
            pstack(1) = 0
            if (pinv(i) > 0) pstack(1) = factors%l_ptr(pinv(i)) + 1
            do while (head > 0)
                j = stack(head)
                jp = pinv(j)
                ! Descend into the next unvisited row of this node's L column
                if (jp > 0) then
                    if (pstack(head) < factors%l_ptr(jp+1)) then
                        child = lr(pstack(head))
                        pstack(head) = pstack(head) + 1
                        if (mark(child) /= k) then
                            mark(child) = k
                            head = head + 1
                            stack(head) = child
                            pstack(head) = 0
                            if (pinv(child) > 0) pstack(head) = factors%l_ptr(pinv(child)) + 1
                        end if
                        cycle
                    end if
                end if
                ! All descendants are done, so this node is final
                top = top - 1
                xi(top) = j
                head = head - 1
            end do
        end do

        ! Numeric phase. Scatter column K, then eliminate with earlier L columns
        ! in topological order.
        do p = cp(k), cp(k+1) - 1
            x(cr(p)) = x(cr(p)) + cv(p)
        end do
        do t = top, n
            j = xi(t)
            jp = pinv(j)
            if (jp == 0) cycle
            do p = factors%l_ptr(jp) + 1, factors%l_ptr(jp+1) - 1
                x(lr(p)) = x(lr(p)) - lv(p) * x(j)
            end do
        end do

        ! Pivot selection: the largest candidate among unpivoted rows
        amax = 0.0d0
        pivot_row = 0
        do t = top, n
            j = xi(t)
            if (pinv(j) /= 0) cycle
            if (abs(x(j)) > amax) then
                amax = abs(x(j))
                pivot_row = j
            end if
        end do
        if (pivot_row == 0) then
            ! No nonzero candidate, or only NaN values: the matrix is singular
            flag = k
            return
        end if
        ! Keep the diagonal when it passes the threshold, which limits fill
        if (pinv(k) == 0) then
            if (abs(x(k)) >= pivot_tol * amax) pivot_row = k
        end if
        pivot = x(pivot_row)

        ! U column K: entries from earlier pivot steps, then the diagonal
        do t = top, n
            j = xi(t)
            jp = pinv(j)
            if (jp == 0) cycle
            nzu = nzu + 1
            ur(nzu) = jp
            uv(nzu) = x(j)
        end do
        nzu = nzu + 1
        ur(nzu) = k
        uv(nzu) = pivot

        ! L column K: unit diagonal on the pivot row, then scaled multipliers.
        ! Row indices stay in original numbering until all rows are pivoted.
        pinv(pivot_row) = k
        nzl = nzl + 1
        lr(nzl) = pivot_row
        lv(nzl) = 1.0d0
        do t = top, n
            j = xi(t)
            if (pinv(j) /= 0) cycle
            nzl = nzl + 1
            lr(nzl) = j
            lv(nzl) = x(j) / pivot
        end do

        ! Clear the work vector for the next column
        x(xi(top:n)) = 0.0d0
    end do

    ! Every row is pivoted now, so L rows can switch to pivot-step numbering
    factors%l_ptr(n+1) = nzl + 1
    factors%u_ptr(n+1) = nzu + 1
    do p = 1, nzl
        lr(p) = pinv(lr(p))
    end do
    factors%n = n
    factors%pivot_step = pinv
    factors%l_rows = lr(:nzl)
    factors%l_values = lv(:nzl)
    factors%u_rows = ur(:nzu)
    factors%u_values = uv(:nzu)
end subroutine

! ------------------------------------------------------------------------------
pure subroutine sparse_lu_solve(factors, b, x)
    !! Solves A*X = B using factors from SPARSE_LU_FACTOR. The row permutation
    !! is applied to B, followed by a forward solve with L and a backward
    !! solve with U, both in pivot-step order.
    type(sparse_lu_factors), intent(in) :: factors
        !! The LU factors of the matrix A.
    real(real64), intent(in), dimension(:) :: b
        !! The N-element right-hand side, not modified.
    real(real64), intent(out), dimension(:) :: x
        !! The N-element solution.

    ! Local Variables
    integer :: i, j, p, n
    real(real64), allocatable, dimension(:) :: w

    n = factors%n
    allocate(w(n), source = 0.0d0)
    do i = 1, n
        w(factors%pivot_step(i)) = b(i)
    end do

    ! Forward solve with the unit lower factor. Entries of column J lie below J.
    do j = 1, n
        do p = factors%l_ptr(j) + 1, factors%l_ptr(j+1) - 1
            w(factors%l_rows(p)) = w(factors%l_rows(p)) - factors%l_values(p) * w(j)
        end do
    end do

    ! Backward solve with the upper factor. The diagonal ends each U column.
    do j = n, 1, -1
        w(j) = w(j) / factors%u_values(factors%u_ptr(j+1) - 1)
        do p = factors%u_ptr(j), factors%u_ptr(j+1) - 2
            w(factors%u_rows(p)) = w(factors%u_rows(p)) - factors%u_values(p) * w(j)
        end do
    end do
    x = w
end subroutine

end module
