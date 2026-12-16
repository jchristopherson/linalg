! linalg_sparse.f90
! SPDX-License-Identifier: MIT
module linalg_sparse
    !! Provides sparse matrix types, conversions, arithmetic, and iterative or direct solvers.
    use iso_fortran_env, only : real64, int64
    use omp_lib, only : omp_in_parallel, omp_get_max_threads, &
        omp_get_thread_limit
    use blas
    use linalg_errors
    use linalg_gmres, only : gmres_restarted
    use linalg_linear_operators, only : linear_operator
    use linalg_sparse_kernels, only : csr_product_arrays, csr_sum_arrays, &
        csr_transpose_arrays, csr_diagonal_arrays, csr_to_msr_arrays, &
        msr_to_csr_arrays, triangular_schedule, &
        msr_schedule_arrays, msr_lu_solve_scheduled, &
        csr_find_entry, coo_to_csr_arrays, band_to_csr_arrays, &
        sparse_lu_factors, sparse_lu_factor, sparse_lu_solve
    use ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_finite
    implicit none
    private
    integer, parameter :: omp_min_nnz = 10000
        !! Matrices with fewer stored entries multiply serially, since a thread
        !! team would cost more than the product itself.
    public :: csr_matrix
    public :: msr_matrix
    public :: size
    public :: create_empty_csr_matrix
    public :: create_empty_msr_matrix
    public :: nonzero_count
    public :: dense_to_csr
    public :: diag_to_csr
    public :: banded_to_csr
    public :: csr_to_dense
    public :: csr_to_msr
    public :: msr_to_csr
    public :: dense_to_msr
    public :: msr_to_dense
    public :: create_csr_matrix
    public :: matmul
    public :: operator(+)
    public :: operator(-)
    public :: operator(*)
    public :: operator(/)
    public :: assignment(=)
    public :: transpose
    public :: sparse_direct_solve
    public :: sparse_direct_solver
    public :: pgmres_solver
    public :: pgmres_solve
    public :: validate_csr_storage
    public :: validate_msr_lu

type :: csr_matrix
    !! A sparse matrix stored in compressed sparse row (CSR) format.
    integer, allocatable, dimension(:) :: row_indices
        !! An M+1 element array containing the indices in V an JA at which the
        !! requested row starts.
    integer, allocatable, dimension(:) :: column_indices
        !! An NNZ-element array, where NNZ is the number of non-zero values,
        !! containing the column indices of each value.
    real(real64), allocatable, dimension(:) :: values
        !! An NNZ-element array, where NNZ is the number of non-zero values,
        !! containing the non-zero values of the matrix.
    integer, private :: n = 0
        !! The number of columns in the matrix.
contains
    procedure, public :: get => csr_get_element
    procedure, public :: extract_diagonal => csr_extract_diagonal
end type

! ------------------------------------------------------------------------------
type :: sparse_direct_solver
    !! Reusable sparse LU or Cholesky solver with separate setup phases.
    private
    type(csr_matrix) :: original
        !! Original pattern and the coefficients of the current factors.
    type(csr_matrix) :: ordered
        !! Symmetrically permuted pattern and numerical coefficients.
    type(sparse_lu_factors) :: factors
        !! Pivoted numerical LU factors of the permuted matrix.
    integer, allocatable, dimension(:) :: chol_parent, chol_ptr, chol_rows
        !! Cholesky elimination tree and symbolic lower-factor pattern.
    real(real64), allocatable, dimension(:) :: chol_values
        !! Numerical lower Cholesky factor in compressed-column order.
    integer, allocatable, dimension(:) :: permutation, source_index
        !! New-to-original unknown mapping and original entry positions.
    real(real64) :: pivot_threshold = 1.0d0
        !! Threshold partial pivoting parameter.
    integer :: refinement_steps = 1
        !! Number of correction solves performed after the initial solve.
    logical :: analyzed = .false.
        !! The ordering and entry mapping have been constructed.
    logical :: factored = .false.
        !! The current numerical factors are usable.
    logical :: positive_definite = .false.
        !! Select Cholesky rather than general pivoted LU.
contains
    procedure :: analyze => direct_analyze
    procedure :: factor => direct_factor
    procedure :: solve => direct_solve
    procedure :: is_analyzed => direct_is_analyzed
    procedure :: is_factored => direct_is_factored
    procedure :: factor_nonzeros => direct_factor_nonzeros
end type

! ------------------------------------------------------------------------------
type :: msr_matrix
    !! A sparse matrix stored in modified sparse row format.
    integer, allocatable, dimension(:) :: indices
        !! An NNZ-element array containing the index information.
    real(real64), allocatable, dimension(:) :: values
        !! An NNZ-element array containing the non-zero values from the
        !! matrix.  The first MIN(M,N) elements contain the diagonal.
    integer :: m = 0
        !! The number of rows in the matrix.
    integer :: n = 0
        !! The number of columns in the matrix.
    integer :: nnz = 0
        !! The number of nonzero values in the matrix.
end type

! ------------------------------------------------------------------------------

interface nonzero_count
    module procedure :: nonzero_count_csr
    module procedure :: nonzero_count_msr
end interface

interface size
    module procedure :: csr_size
    module procedure :: msr_size
end interface

interface matmul
    module procedure :: csr_mtx_mtx_mult
    module procedure :: csr_mtx_vec_mult
end interface

interface operator(+)
    module procedure :: csr_mtx_add
end interface

interface operator(-)
    module procedure :: csr_mtx_sub
end interface

interface operator(*)
    module procedure :: csr_mtx_mult_scalar_1
    module procedure :: csr_mtx_mult_scalar_2
end interface

interface operator(/)
    module procedure :: csr_mtx_divide_scalar_1
end interface

interface assignment(=)
    module procedure :: csr_assign_to_dense
    module procedure :: dense_assign_to_csr
    module procedure :: msr_assign_to_dense
    module procedure :: dense_assign_to_msr
    module procedure :: csr_assign_to_msr
    module procedure :: msr_assign_to_csr
end interface

interface transpose
    module procedure :: csr_transpose
end interface

interface sparse_direct_solve
    module procedure :: csr_solve_sparse_direct
end interface

! Private adapters that expose CSR and ILUT data to the native GMRES core.
! Each stores its own copy of the data so the operator is fixed for a solve.
type, extends(linear_operator) :: csr_gmres_operator
    integer :: n = 0
        !! Order of the square CSR matrix.
    type(csr_matrix) :: matrix
        !! Copy of the CSR matrix whose products are formed by APPLY.
contains
    procedure :: size => csr_gmres_size
    procedure :: apply => csr_gmres_apply
end type

type, extends(linear_operator) :: msr_gmres_preconditioner
    integer :: n = 0
        !! Order of the ILUT factors.
    type(msr_matrix) :: factors
        !! Copy of the ILUT factors in MSR form.
    integer, allocatable, dimension(:) :: upper_rows
        !! Pointers to the starts of the upper-factor rows.
    type(triangular_schedule) :: sched
        !! Level sets for the triangular solves, built once per GMRES solve.
contains
    procedure :: size => msr_gmres_size
    procedure :: apply => msr_gmres_apply
end type

interface pgmres_solver
    module procedure :: csr_pgmres_solver
end interface

interface pgmres_solve
    !! Solves a CSR system with optional nonterminating status reporting.
    module procedure :: csr_pgmres_solve
end interface
contains
! ******************************************************************************
! CSR ROUTINES
! ------------------------------------------------------------------------------
function csr_get_element(this, i, j) result(rst)
    !! Retrieves the element at the specified row and column.
    class(csr_matrix), intent(in) :: this
        !! The CSR matrix object.
    integer, intent(in) :: i
        !! The row index.
    integer, intent(in) :: j
        !! The column index.
    real(real64) :: rst
        !! The value at the specified row and column.

    ! Local Variables
    integer :: iadd
    logical :: sorted

    ! Initialization
    sorted = .false.

    ! Input Checking
    if (i < 1 .or. i > size(this, 1)) error stop 2
    if (j < 1 .or. j > size(this, 2)) error stop 3

    ! Process
    if (.not.allocated(this%row_indices) .or. &
        .not.allocated(this%column_indices) .or. &
        .not.allocated(this%values)) &
    then
        rst = 0.0d0
        return
    end if
    iadd = csr_find_entry(i, j, this%column_indices, this%row_indices, sorted)
    if (iadd == 0) then
        rst = 0.0d0
    else
        rst = this%values(iadd)
    end if
end function

! ------------------------------------------------------------------------------
pure function csr_size(x, dim) result(rst)
    !! Returns the size of the matrix along the specified dimension.
    class(csr_matrix), intent(in) :: x
        !! The CSR matrix object.
    integer, intent(in) :: dim
        !! The dimension to return the size of.
    integer :: rst
        !! The size of the matrix along the specified dimension.

    ! Process
    select case (dim)
    case (1)
        if (allocated(x%row_indices)) then
            rst = size(x%row_indices) - 1
        else
            rst = 0
        end if
    case (2)
        rst = x%n
    case default
        rst = 0
    end select
end function

! ------------------------------------------------------------------------------
pure function nonzero_count_csr(x) result(rst)
    !! Returns the number of non-zero values in the matrix.
    class(csr_matrix), intent(in) :: x
        !! The CSR matrix object.
    integer :: rst
        !! The number of non-zero values in the matrix.

    ! Process
    if (allocated(x%values)) then
        rst = size(x%values)
    else
        rst = 0
    end if
end function

! ------------------------------------------------------------------------------
pure function create_empty_csr_matrix(m, n, nnz) result(rst)
    !! Creates an empty CSR matrix.
    integer, intent(in) :: m
        !! The number of rows in the matrix.
    integer, intent(in) :: n
        !! The number of columns in the matrix.
    integer, intent(in) :: nnz
        !! The number of non-zero values in the matrix.
    type(csr_matrix) :: rst
        !! The empty CSR matrix.

    ! Local Variables
    integer :: m1
    
    ! Initialization
    m1 = m + 1

    ! Input Checking
    if (m < 0) then
        error stop 1
    end if
    if (n < 0) then
        error stop 2
    end if
    if (nnz < 0) then
        error stop 3
    end if

    ! Allocation
    rst%n = n
    allocate(rst%row_indices(m1), rst%column_indices(nnz), source = 0)
    allocate(rst%values(nnz), source = 0.0d0)
end function

! ------------------------------------------------------------------------------
pure function dense_to_csr(a) result(rst)
    !! Converts a dense matrix to a CSR matrix.
    real(real64), intent(in), dimension(:,:) :: a
        !! The dense matrix to convert.
    type(csr_matrix) :: rst
        !! The CSR matrix.

    ! Local Variables
    integer :: i, j, k, m, n, nnz
    real(real64) :: t
    
    ! Initialization
    t = 2.0d0 * epsilon(t)
    m = size(a, 1)
    n = size(a, 2)
    nnz = 0

    ! Determine how many non-zero values exist
    do j = 1, n
        do i = 1, m
            if (abs(a(i,j)) > t) then
                nnz = nnz + 1
            end if
        end do
    end do

    ! Memory Allocation
    rst = create_empty_csr_matrix(m, n, nnz)

    ! Store the non-zero values
    k = 1
    rst%row_indices(1) = 1
    do i = 1, m
        inner_loop : do j = 1, n
            if (abs(a(i,j)) < t) cycle inner_loop
            rst%column_indices(k) = j
            rst%values(k) = a(i,j)
            k = k + 1
        end do inner_loop
        rst%row_indices(i+1) = k
    end do
end function

! ------------------------------------------------------------------------------
pure function banded_to_csr(m, ml, mu, a) result(rst)
    !! Converts a banded matrix to a CSR matrix.
    integer, intent(in) :: m
        !! The number of rows in the banded matrix.
    integer, intent(in) :: ml
        !! The number of lower diagonals in the banded matrix.
    integer, intent(in) :: mu
        !! The number of upper diagonals in the banded matrix.
    real(real64), intent(in), dimension(:,:) :: a
        !! The banded matrix to convert.
    type(csr_matrix) :: rst
        !! The CSR matrix.

    ! Local Variables
    integer :: n, lda
    integer, allocatable, dimension(:) :: ia, ja
    real(real64), allocatable, dimension(:) :: v
    
    ! Initialization
    lda = size(a, 1)
    n = size(a, 2)

    ! Input Checking
    if (ml < 0 .or. mu < 0) then
        error stop 2
    end if
    if (lda /= ml + mu + 1) then
        error stop 3
    end if

    ! Process
    call band_to_csr_arrays(m, n, ml, mu, a, v, ja, ia)

    ! Put into the sparse matrix structure
    allocate(rst%row_indices(m + 1), source = ia)
    allocate(rst%column_indices(size(ja)), source = ja)
    allocate(rst%values(size(v)), source = v)
    rst%n = n
end function

! ------------------------------------------------------------------------------
pure function csr_to_dense(a) result(x)
    !! Converts a CSR matrix to a dense matrix.
    class(csr_matrix), intent(in) :: a
        !! The CSR matrix to convert.
    real(real64), allocatable, dimension(:,:) :: x
        !! The dense matrix.

    ! Local Variables
    integer :: i, j, k, m, n, nnz
    
    ! Initialization
    m = size(a, 1)
    n = size(a, 2)
    nnz = nonzero_count(a)
    allocate(x(m, n), source = 0.0d0)
    
    ! Process
    do i = 1, m
        do k = a%row_indices(i), a%row_indices(i+1) - 1
            j = a%column_indices(k)
            x(i,j) = a%values(k)
        end do
    end do
end function

! ------------------------------------------------------------------------------
pure function diag_to_csr(a) result(rst)
    !! Converts a diagonal matrix to a CSR matrix.
    real(real64), intent(in), dimension(:) :: a
        !! The diagonal matrix to convert.
    type(csr_matrix) :: rst
        !! The CSR matrix.

    ! Local Variables
    integer :: i, n, n1
    
    ! Initialization
    n = size(a)
    n1 = n + 1

    ! Allocation
    allocate(rst%row_indices(n1), rst%column_indices(n))
    allocate(rst%values(n), source = a)
    rst%n = n

    ! Populate IA & JA
    do i = 1, n
        rst%column_indices(i) = i
        rst%row_indices(i) = i
    end do
    rst%row_indices(n1) = n1
end function

! ------------------------------------------------------------------------------
pure subroutine csr_assign_to_dense(dense, sparse)
    !! Assigns the values of a CSR matrix to a dense matrix.
    real(real64), intent(out), dimension(:,:) :: dense
        !! The dense matrix.
    class(csr_matrix), intent(in) :: sparse
        !! The CSR matrix.

    ! Process
    dense = csr_to_dense(sparse)
end subroutine

! ------------------------------------------------------------------------------
pure subroutine dense_assign_to_csr(sparse, dense)
    !! Assigns the values of a dense matrix to a CSR matrix.
    type(csr_matrix), intent(out) :: sparse
        !! The CSR matrix.
    real(real64), intent(in), dimension(:,:) :: dense
        !! The dense matrix.

    ! Process
    sparse = dense_to_csr(dense)
end subroutine

! ------------------------------------------------------------------------------
pure function csr_mtx_mtx_mult(a, b) result(rst)
    !! Multiplies two CSR matrices together.
    class(csr_matrix), intent(in) :: a
        !! The first CSR matrix.
    class(csr_matrix), intent(in) :: b
        !! The second CSR matrix.
    type(csr_matrix) :: rst
        !! The resulting CSR matrix.

    ! Local Variables
    integer :: m, n, k

    ! Input Check
    m = size(a, 1)
    k = size(a, 2)
    n = size(b, 2)
    if (size(b, 1) /= k) then
        error stop 2
    end if

    ! Two-pass symbolic/numeric product performed by the native kernel
    call csr_product_arrays(m, k, n, a%values, a%column_indices, &
        a%row_indices, b%values, b%column_indices, b%row_indices, &
        rst%values, rst%column_indices, rst%row_indices)
    rst%n = n
end function

! ------------------------------------------------------------------------------
pure function csr_mtx_vec_mult(a, b) result(rst)
    !! Multiplies a CSR matrix by a vector.
    class(csr_matrix), intent(in) :: a
        !! The CSR matrix.
    real(real64), intent(in), dimension(:) :: b
        !! The vector.
    real(real64), allocatable, dimension(:) :: rst
        !! The resulting vector.

    ! Local Variables
    integer :: i, k, k1, k2, n, p
    real(real64) :: t

    ! Initialization
    n = size(a, 1)
    p = size(a, 2)

    ! Input Check
    if (size(b) /= p) then
        error stop 2
    end if

    ! Memory Allocation
    allocate(rst(n))

    ! Process
    do i = 1, n
        t = 0.0d0
        k1 = a%row_indices(i)
        k2 = a%row_indices(i+1) - 1
        do k = k1, k2
            t = t + a%values(k) * b(a%column_indices(k))
        end do
        rst(i) = t
    end do
end function

! ------------------------------------------------------------------------------
pure function csr_mtx_add(a, b) result(rst)
    !! Adds two CSR matrices.
    class(csr_matrix), intent(in) :: a
        !! The first CSR matrix.
    class(csr_matrix), intent(in) :: b
        !! The second CSR matrix.
    type(csr_matrix) :: rst
        !! The resulting CSR matrix.

    ! Local Variables
    integer :: m, n

    ! Input Checking
    m = size(a, 1)
    n = size(a, 2)
    if (size(b, 1) /= m .or. size(b, 2) /= n) then
        error stop 2
    end if

    ! Pattern union and summation performed by the native kernel
    call csr_sum_arrays(m, n, a%values, a%column_indices, a%row_indices, &
        b%values, b%column_indices, b%row_indices, 1.0d0, rst%values, &
        rst%column_indices, rst%row_indices)
    rst%n = n
end function

! ------------------------------------------------------------------------------
pure function csr_mtx_sub(a, b) result(rst)
    !! Subtracts two CSR matrices.
    class(csr_matrix), intent(in) :: a
        !! The first CSR matrix.
    class(csr_matrix), intent(in) :: b
        !! The second CSR matrix.
    type(csr_matrix) :: rst
        !! The resulting CSR matrix.

    ! Local Variables
    integer :: m, n

    ! Initialization
    m = size(a, 1)
    n = size(a, 2)

    ! Input Checking
    if (size(b, 1) /= m .or. size(b, 2) /= n) then
        error stop 2
    end if

    ! Pattern union and subtraction performed by the native kernel
    call csr_sum_arrays(m, n, a%values, a%column_indices, a%row_indices, &
        b%values, b%column_indices, b%row_indices, -1.0d0, rst%values, &
        rst%column_indices, rst%row_indices)
    rst%n = n
end function

! ------------------------------------------------------------------------------
pure function csr_mtx_mult_scalar_1(a, b) result(rst)
    !! Multiplies a CSR matrix by a scalar.
    class(csr_matrix), intent(in) :: a
        !! The CSR matrix.
    real(real64), intent(in) :: b
        !! The scalar.
    type(csr_matrix) :: rst
        !! The resulting CSR matrix.

    ! Local Variables
    integer :: m, n, nnz
    
    ! Initialization
    m = size(a, 1)
    n = size(a, 2)
    nnz = nonzero_count(a)

    ! Process
    rst = create_empty_csr_matrix(m, n, nnz)

    ! Compute the product
    rst%row_indices = a%row_indices
    rst%column_indices = a%column_indices
    rst%values = b * a%values
end function

! ------------------------------------------------------------------------------
pure function csr_mtx_mult_scalar_2(a, b) result(rst)
    !! Multiplies a scalar by a CSR matrix.
    real(real64), intent(in) :: a
        !! The scalar.
    class(csr_matrix), intent(in) :: b
        !! The CSR matrix.
    type(csr_matrix) :: rst
        !! The resulting CSR matrix.

    ! Local Variables
    integer :: m, n, nnz
    
    ! Initialization
    m = size(b, 1)
    n = size(b, 2)
    nnz = nonzero_count(b)

    ! Process
    rst = create_empty_csr_matrix(m, n, nnz)

    ! Compute the product
    rst%row_indices = b%row_indices
    rst%column_indices = b%column_indices
    rst%values = a * b%values
end function

! ------------------------------------------------------------------------------
pure function csr_mtx_divide_scalar_1(a, b) result(rst)
    !! Divides a CSR matrix by a scalar.
    class(csr_matrix), intent(in) :: a
        !! The CSR matrix.
    real(real64), intent(in) :: b
        !! The scalar.
    type(csr_matrix) :: rst

    ! Local Variables
    integer :: m, n, nnz
    
    ! Initialization
    m = size(a, 1)
    n = size(a, 2)
    nnz = nonzero_count(a)

    ! Process
    rst = create_empty_csr_matrix(m, n, nnz)

    ! Compute the product
    rst%row_indices = a%row_indices
    rst%column_indices = a%column_indices
    rst%values = a%values / b
end function

! ------------------------------------------------------------------------------
pure function csr_transpose(a) result(rst)
    !! Transposes a CSR matrix.
    class(csr_matrix), intent(in) :: a
        !! The CSR matrix.
    type(csr_matrix) :: rst
        !! The transposed CSR matrix.

    ! Local Variables
    integer :: m, n, nnz

    ! Initialization
    m = size(a, 1)
    n = size(a, 2)
    nnz = nonzero_count(a)
    rst = create_empty_csr_matrix(n, m, nnz)

    ! Process
    call csr_transpose_arrays(m, n, a%values, a%column_indices, &
        a%row_indices, rst%values, rst%column_indices, rst%row_indices)
end function

! ------------------------------------------------------------------------------
pure function csr_extract_diagonal(a) result(diag)
    !! Extracts the diagonal from a CSR matrix.
    class(csr_matrix), intent(in) :: a
        !! The CSR matrix.
    real(real64), allocatable, dimension(:) :: diag
        !! The diagonal values.

    ! Local Variables
    integer :: m, n, mn

    ! Initialization
    m = size(a, 1)
    n = size(a, 2)
    mn = min(m, n)
    allocate(diag(mn))

    ! Process
    call csr_diagonal_arrays(m, n, a%values, a%column_indices, &
        a%row_indices, diag)
end function

! ------------------------------------------------------------------------------
pure function validate_csr_storage(a) result(flag)
    !! Validates nonempty finite CSR storage before raw-array solver calls.
    !! Rectangular matrices and zero rows are accepted by this storage check;
    !! individual solvers impose their own square-system requirements.
    class(csr_matrix), intent(in) :: a
        !! Matrix to inspect without modification. Rows may be unsorted, but
        !! column indices within each row must be unique and in range.
    integer :: flag
        !! LA_NO_ERROR on success; LA_NOT_INITIALIZED_ERROR for missing arrays;
        !! LA_INVALID_INPUT_ERROR for empty dimensions or nonfinite values;
        !! LA_MATRIX_FORMAT_ERROR for inconsistent lengths, pointers, or columns.
    integer :: rows, columns, stored, row, entry
    integer, allocatable :: seen(:)

    flag = LA_NOT_INITIALIZED_ERROR
    if (.not.allocated(a%row_indices) .or. &
        .not.allocated(a%column_indices) .or. .not.allocated(a%values)) return
    rows = size(a, 1)
    columns = size(a, 2)
    flag = LA_INVALID_INPUT_ERROR
    if (rows < 1 .or. columns < 1) return
    if (.not.all(ieee_is_finite(a%values))) return
    stored = size(a%values)
    flag = LA_MATRIX_FORMAT_ERROR
    if (size(a%column_indices) /= stored) return
    if (a%row_indices(1) /= 1 .or. a%row_indices(rows+1) /= stored+1) return
    if (any(a%row_indices < 1) .or. any(a%row_indices > stored+1)) return
    if (any(a%row_indices(2:) < a%row_indices(:rows))) return
    if (any(a%column_indices < 1) .or. any(a%column_indices > columns)) return
    allocate(seen(columns), source = 0)
    do row = 1, rows
        do entry = a%row_indices(row), a%row_indices(row+1)-1
            if (seen(a%column_indices(entry)) == row) return
            seen(a%column_indices(entry)) = row
        end do
    end do
    flag = LA_NO_ERROR
end function

pure function validate_msr_lu(lu, ju) result(flag)
    !! Validates the combined MSR triangular factors used by the LU solve.
    !! The diagonal contains inverse U pivots, not the original U diagonal.
    !! The unused value at N+1 and unused trailing capacity are not inspected.
    class(msr_matrix), intent(in) :: lu
        !! Nonempty square factors with row pointers in INDICES(1:N+1),
        !! followed by lower entries and then upper entries within each row.
    integer, intent(in) :: ju(:)
        !! N pointers splitting each row into its strict lower and upper parts.
    integer :: flag
        !! LA_NO_ERROR on success; LA_NOT_INITIALIZED_ERROR for missing arrays;
        !! LA_MATRIX_NOT_SQUARE_ERROR or LA_MATRIX_DIMENSION_ERROR for sizes;
        !! LA_INVALID_INPUT_ERROR for empty factors; LA_MATRIX_FORMAT_ERROR
        !! for invalid pointers or nontriangular columns; or
        !! LA_SINGULAR_MATRIX_ERROR for zero inverse pivots/nonfinite factors.
    integer :: order, stored, row, first, split, last

    flag = LA_MATRIX_NOT_SQUARE_ERROR
    order = size(lu, 1)
    if (size(lu, 2) /= order) return
    flag = LA_MATRIX_DIMENSION_ERROR
    if (size(ju) /= order) return
    flag = LA_NOT_INITIALIZED_ERROR
    if (.not.allocated(lu%values) .or. .not.allocated(lu%indices)) return
    flag = LA_INVALID_INPUT_ERROR
    if (order < 1) return
    stored = size(lu%values)
    flag = LA_MATRIX_FORMAT_ERROR
    if (size(lu%indices) /= stored .or. stored < order+1) return
    if (lu%indices(1) /= order+2) return
    if (any(lu%indices(:order+1) < order+2) .or. &
        any(lu%indices(:order+1) > stored+1)) return
    if (any(lu%indices(2:order+1) < lu%indices(:order))) return
    do row = 1, order
        first = lu%indices(row)
        split = ju(row)
        last = lu%indices(row+1) - 1
        if (split < first .or. split > last+1) return
        if (any(lu%indices(first:split-1) < 1) .or. &
            any(lu%indices(first:split-1) >= row)) return
        if (any(lu%indices(split:last) <= row) .or. &
            any(lu%indices(split:last) > order)) return
    end do
    flag = LA_SINGULAR_MATRIX_ERROR
    if (any(lu%values(:order) == 0.0d0)) return
    if (.not.all(ieee_is_finite(lu%values(:order)))) return
    if (.not.all(ieee_is_finite(lu%values(order+2:lu%indices(order+1)-1)))) return
    flag = LA_NO_ERROR
end function

subroutine direct_analyze(this, a, flag, ordering, pivot_threshold, &
    refinement_steps, matrix_type)
    !! Analyze a CSR pattern and cache a symmetric permutation. The optional
    !! RCM ordering is a bandwidth heuristic, not a fill or memory guarantee.
    !! Cholesky analysis additionally builds the symbolic lower-factor pattern.
    !! Failure clears the previous analysis and numerical factors.
    class(sparse_direct_solver), intent(inout) :: this
        !! Solver to initialize.
    class(csr_matrix), intent(in) :: a
        !! Nonempty, finite square CSR matrix with unique row entries.
    integer, intent(out) :: flag
        !! LA_NO_ERROR, a CSR validation status, LA_MATRIX_NOT_SQUARE_ERROR,
        !! LA_MATRIX_FORMAT_ERROR for nonsymmetric SPD storage,
        !! LA_INVALID_INPUT_ERROR for options, or LA_OUT_OF_MEMORY_ERROR
        !! for Cholesky index capacity or checked symbolic allocation.
    character(len=*), intent(in), optional :: ordering
        !! 'natural' (default) or 'rcm' for reverse Cuthill-McKee.
    real(real64), intent(in), optional :: pivot_threshold
        !! Finite threshold in (0,1]; defaults to full partial pivoting.
    integer, intent(in), optional :: refinement_steps
        !! Nonnegative number of correction solves; defaults to one.
    character(len=*), intent(in), optional :: matrix_type
        !! 'general' (default) or 'positive_definite' for Cholesky.
    type(csr_matrix) :: empty_matrix
    type(sparse_lu_factors) :: empty_factors
    integer, allocatable, dimension(:) :: inverse
    integer :: n, nnz, i, j, p, q, threads
    character(len=7) :: method

    this%analyzed = .false.
    this%factored = .false.
    this%positive_definite = .false.
    this%original = empty_matrix
    this%ordered = empty_matrix
    this%factors = empty_factors
    if (allocated(this%permutation)) deallocate(this%permutation)
    if (allocated(this%source_index)) deallocate(this%source_index)
    if (allocated(this%chol_parent)) deallocate(this%chol_parent)
    if (allocated(this%chol_ptr)) deallocate(this%chol_ptr)
    if (allocated(this%chol_rows)) deallocate(this%chol_rows)
    if (allocated(this%chol_values)) deallocate(this%chol_values)
    this%pivot_threshold = 1.0d0
    this%refinement_steps = 1
    flag = validate_csr_storage(a)
    if (flag /= LA_NO_ERROR) return
    n = size(a, 1)
    if (size(a, 2) /= n) then
        flag = LA_MATRIX_NOT_SQUARE_ERROR
        return
    end if
    method = 'natural'
    if (present(matrix_type)) then
        select case (matrix_type)
        case ('general')
            this%positive_definite = .false.
        case ('positive_definite')
            this%positive_definite = .true.
        case default
            flag = LA_INVALID_INPUT_ERROR
            return
        end select
    end if
    if (this%positive_definite) then
        if (present(pivot_threshold)) then
            flag = LA_INVALID_INPUT_ERROR
            return
        end if
        flag = direct_symmetric(a)
        if (flag /= LA_NO_ERROR) return
    end if
    if (present(ordering)) then
        if (ordering /= 'natural' .and. ordering /= 'rcm') then
            flag = LA_INVALID_INPUT_ERROR
            return
        end if
        method = ordering
    end if
    if (present(pivot_threshold)) then
        if (.not.ieee_is_finite(pivot_threshold)) then
            flag = LA_INVALID_INPUT_ERROR
            return
        end if
        if (pivot_threshold <= 0.0d0 .or. pivot_threshold > 1.0d0) then
            flag = LA_INVALID_INPUT_ERROR
            return
        end if
        this%pivot_threshold = pivot_threshold
    end if
    if (present(refinement_steps)) then
        if (refinement_steps < 0) then
            flag = LA_INVALID_INPUT_ERROR
            return
        end if
        this%refinement_steps = refinement_steps
    end if
    nnz = size(a%values)
    allocate(this%permutation(n), this%source_index(nnz), inverse(n))
    if (method == 'rcm') then
        call direct_rcm_order(a, this%permutation)
    else
        this%permutation = [(i, i=1,n)]
    end if
    do i = 1, n
        inverse(this%permutation(i)) = i
    end do
    this%original = a
    this%ordered = create_empty_csr_matrix(n, n, nnz)
    q = 1
    do i = 1, n
        this%ordered%row_indices(i) = q
        j = this%permutation(i)
        q = q+(a%row_indices(j+1)-a%row_indices(j))
    end do
    this%ordered%row_indices(n+1) = q
    threads = direct_thread_count(nnz)
    if (threads > 1) then
        !$omp parallel do default(shared) private(i,j,p,q) schedule(static) &
        !$omp num_threads(threads)
        do i = 1, n
            j = this%permutation(i)
            q = this%ordered%row_indices(i)
            do p = a%row_indices(j), a%row_indices(j+1)-1
                this%ordered%column_indices(q) = inverse(a%column_indices(p))
                this%source_index(q) = p
                q = q+1
            end do
        end do
        !$omp end parallel do
    else
        do i = 1, n
            j = this%permutation(i)
            q = this%ordered%row_indices(i)
            do p = a%row_indices(j), a%row_indices(j+1)-1
                this%ordered%column_indices(q) = inverse(a%column_indices(p))
                this%source_index(q) = p
                q = q+1
            end do
        end do
    end if
    if (this%positive_definite) then
        call direct_cholesky_analyze(this, flag)
        if (flag /= LA_NO_ERROR) return
    end if
    this%analyzed = .true.
    flag = LA_NO_ERROR
end subroutine

! ------------------------------------------------------------------------------
subroutine direct_rcm_order(a, permutation)
    !! Compute RCM on the undirected structural graph of A plus its transpose.
    !! Components begin at their first unvisited vertex. Newly discovered
    !! neighbors are sorted by structural degree, then by vertex number.
    class(csr_matrix), intent(in) :: a
        !! Valid square CSR matrix.
    integer, intent(out), dimension(:) :: permutation
        !! New-to-original vertex mapping.
    type(csr_matrix) :: at
    integer, allocatable, dimension(:) :: queue, marker
    integer(int64), allocatable, dimension(:) :: degree
    logical, allocatable, dimension(:) :: visited
    integer :: n, i, root, head, tail, first, vertex, p, neighbor

    n = size(a, 1)
    at = transpose(a)
    allocate(queue(n), degree(n), visited(n), marker(n))
    visited = .false.
    marker = 0
    do i = 1, n
        degree(i) = 0
        marker(i) = i
        do p = a%row_indices(i), a%row_indices(i+1)-1
            neighbor = a%column_indices(p)
            if (marker(neighbor) == i) cycle
            marker(neighbor) = i
            degree(i) = degree(i)+1
        end do
        do p = at%row_indices(i), at%row_indices(i+1)-1
            neighbor = at%column_indices(p)
            if (marker(neighbor) == i) cycle
            marker(neighbor) = i
            degree(i) = degree(i)+1
        end do
    end do
    head = 1
    tail = 0
    do root = 1, n
        if (visited(root)) cycle
        tail = tail+1
        queue(tail) = root
        visited(root) = .true.
        do while (head <= tail)
            vertex = queue(head)
            head = head+1
            first = tail+1
            do p = a%row_indices(vertex), a%row_indices(vertex+1)-1
                neighbor = a%column_indices(p)
                if (visited(neighbor)) cycle
                visited(neighbor) = .true.
                tail = tail+1
                queue(tail) = neighbor
            end do
            do p = at%row_indices(vertex), at%row_indices(vertex+1)-1
                neighbor = at%column_indices(p)
                if (visited(neighbor)) cycle
                visited(neighbor) = .true.
                tail = tail+1
                queue(tail) = neighbor
            end do
            call direct_sort_neighbors(queue(first:tail), degree)
        end do
    end do
    do i = 1, n
        permutation(i) = queue(n+1-i)
    end do
end subroutine

! ------------------------------------------------------------------------------
function direct_symmetric(a) result(flag)
    !! Check symmetric storage and values, allowing roundoff-level differences.
    class(csr_matrix), intent(in) :: a
        !! Valid square CSR matrix.
    integer :: flag
        !! LA_NO_ERROR or LA_MATRIX_FORMAT_ERROR.
    type(csr_matrix) :: at
    integer, allocatable, dimension(:) :: mark, slot
    integer :: n, i, p, j
    real(real64) :: left, right, scale
    n = size(a, 1)
    at = transpose(a)
    allocate(mark(n), slot(n), source=0)
    flag = LA_MATRIX_FORMAT_ERROR
    do i = 1, n
        if (a%row_indices(i+1)-a%row_indices(i) /= &
            at%row_indices(i+1)-at%row_indices(i)) return
        do p = a%row_indices(i), a%row_indices(i+1)-1
            j = a%column_indices(p)
            mark(j) = i
            slot(j) = p
        end do
        do p = at%row_indices(i), at%row_indices(i+1)-1
            j = at%column_indices(p)
            if (mark(j) /= i) return
            left = a%values(slot(j))
            right = at%values(p)
            scale = max(abs(left), abs(right))
            if (abs(left*0.5d0-right*0.5d0) > &
                50.0d0*epsilon(0.0d0)*scale) return
        end do
    end do
    flag = LA_NO_ERROR
end function

! ------------------------------------------------------------------------------
subroutine direct_cholesky_analyze(this, flag)
    !! Construct the elimination tree and lower-factor structural pattern.
    class(sparse_direct_solver), intent(inout) :: this
        !! Solver with an ordered CSR pattern.
    integer, intent(out) :: flag
        !! LA_NO_ERROR or LA_OUT_OF_MEMORY_ERROR for index capacity.
    type(csr_matrix) :: at
    integer, allocatable, dimension(:) :: ancestor, mark, counts, next
    integer :: n, k, p, i, previous, stat
    integer(int64) :: total
    n = size(this%ordered, 1)
    at = transpose(this%ordered)
    allocate(this%chol_parent(n), ancestor(n), mark(n), counts(n), next(n))
    this%chol_parent = 0
    ancestor = 0
    ! Compress ancestor paths as upper-triangular columns are visited to
    ! construct the elimination tree without explicitly forming the fill.
    do k = 1, n
        do p = at%row_indices(k), at%row_indices(k+1)-1
            i = at%column_indices(p)
            do while (i > 0 .and. i < k)
                previous = ancestor(i)
                ancestor(i) = k
                if (previous == 0) this%chol_parent(i) = k
                i = previous
            end do
        end do
    end do
    mark = 0
    counts = 1
    ! A column's tree reach identifies the lower-factor entries in that row.
    ! Count first, then repeat the reach to populate columns in row order.
    do k = 1, n
        do p = at%row_indices(k), at%row_indices(k+1)-1
            i = at%column_indices(p)
            do while (i > 0 .and. i < k)
                if (mark(i) == k) exit
                mark(i) = k
                counts(i) = counts(i)+1
                i = this%chol_parent(i)
            end do
        end do
    end do
    allocate(this%chol_ptr(n+1))
    this%chol_ptr(1) = 1
    total = 1
    flag = LA_OUT_OF_MEMORY_ERROR
    do i = 1, n
        total = total+int(counts(i),int64)
        if (total > int(huge(i),int64)) return
        this%chol_ptr(i+1) = int(total)
    end do
    allocate(this%chol_rows(int(total)-1), stat=stat)
    if (stat /= 0) return
    do i = 1, n
        this%chol_rows(this%chol_ptr(i)) = i
        next(i) = this%chol_ptr(i)+1
    end do
    mark = 0
    do k = 1, n
        do p = at%row_indices(k), at%row_indices(k+1)-1
            i = at%column_indices(p)
            do while (i > 0 .and. i < k)
                if (mark(i) == k) exit
                mark(i) = k
                this%chol_rows(next(i)) = k
                next(i) = next(i)+1
                i = this%chol_parent(i)
            end do
        end do
    end do
    flag = LA_NO_ERROR
end subroutine

! ------------------------------------------------------------------------------
subroutine direct_cholesky_factor(this, flag)
    !! Numerically factor the ordered SPD matrix using its symbolic pattern.
    class(sparse_direct_solver), intent(inout) :: this
        !! Analyzed solver with current ordered coefficients.
    integer, intent(out) :: flag
        !! LA_NO_ERROR, LA_POSITIVE_DEFINITE_ERROR, or allocation failure.
    type(csr_matrix) :: at
    integer, allocatable, dimension(:) :: mark, reach, next
    integer(int64), allocatable, dimension(:) :: key
    real(real64), allocatable, dimension(:) :: work
    real(real64) :: value, diagonal
    integer :: n, k, p, i, count, t, j, stat

    n = size(this%ordered, 1)
    at = transpose(this%ordered)
    if (allocated(this%chol_values)) deallocate(this%chol_values)
    allocate(this%chol_values(size(this%chol_rows)), stat=stat)
    flag = LA_OUT_OF_MEMORY_ERROR
    if (stat /= 0) return
    allocate(mark(n), reach(n), next(n), key(n), work(n), stat=stat)
    if (stat /= 0) return
    mark = 0
    work = 0.0d0
    next = this%chol_ptr(:n)+1
    key = [(int(i,int64), i=1,n)]
    flag = LA_POSITIVE_DEFINITE_ERROR
    do k = 1, n
        count = 0
        do p = at%row_indices(k), at%row_indices(k+1)-1
            i = at%column_indices(p)
            if (i > k) cycle
            work(i) = at%values(p)
            do while (i > 0 .and. i < k)
                if (mark(i) == k) exit
                mark(i) = k
                count = count+1
                reach(count) = i
                i = this%chol_parent(i)
            end do
        end do
        ! Increasing vertex order is a valid order for the left-looking
        ! updates; each completed column contributes to later row entries.
        call direct_sort_neighbors(reach(:count), key)
        diagonal = work(k)
        do t = 1, count
            i = reach(t)
            value = work(i)/this%chol_values(this%chol_ptr(i))
            if (.not.ieee_is_finite(value)) return
            do p = this%chol_ptr(i)+1, next(i)-1
                j = this%chol_rows(p)
                work(j) = work(j)-this%chol_values(p)*value
            end do
            diagonal = diagonal-value*value
            this%chol_values(next(i)) = value
            next(i) = next(i)+1
        end do
        if (.not.ieee_is_finite(diagonal) .or. diagonal <= 0.0d0) return
        this%chol_values(this%chol_ptr(k)) = sqrt(diagonal)
        work(k) = 0.0d0
        do t = 1, count
            work(reach(t)) = 0.0d0
        end do
    end do
    flag = LA_NO_ERROR
end subroutine

! ------------------------------------------------------------------------------
subroutine direct_cholesky_solve(this, b, x)
    !! Apply prepared sparse lower and transposed-lower triangular solves.
    class(sparse_direct_solver), intent(in) :: this
        !! Solver with numerical Cholesky factors.
    real(real64), intent(in), dimension(:) :: b
        !! Right-hand side in ordered coordinates.
    real(real64), intent(out), dimension(:) :: x
        !! Solution in ordered coordinates.
    integer :: i, p, n
    n = size(b)
    x = b
    do i = 1, n
        x(i) = x(i)/this%chol_values(this%chol_ptr(i))
        do p = this%chol_ptr(i)+1, this%chol_ptr(i+1)-1
            x(this%chol_rows(p)) = x(this%chol_rows(p)) - &
                this%chol_values(p)*x(i)
        end do
    end do
    do i = n, 1, -1
        do p = this%chol_ptr(i)+1, this%chol_ptr(i+1)-1
            x(i) = x(i)-this%chol_values(p)*x(this%chol_rows(p))
        end do
        x(i) = x(i)/this%chol_values(this%chol_ptr(i))
    end do
end subroutine

! ------------------------------------------------------------------------------
subroutine direct_sort_neighbors(nodes, degree)
    !! Heap-sort discovered vertices in ascending degree and vertex order.
    integer, intent(inout), dimension(:) :: nodes
        !! Discovered vertices, sorted in place.
    integer(int64), intent(in), dimension(:) :: degree
        !! Structural degree key for every vertex.
    integer :: count, start, last, parent, child, value
    count = size(nodes)
    do start = count/2, 1, -1
        parent = start
        value = nodes(parent)
        do while (parent <= count/2)
            child = 2*parent
            if (child < count) then
                if (direct_degree_greater(nodes(child+1), nodes(child), &
                    degree)) child = child+1
            end if
            if (.not.direct_degree_greater(nodes(child), value, degree)) exit
            nodes(parent) = nodes(child)
            parent = child
        end do
        nodes(parent) = value
    end do
    do last = count, 2, -1
        value = nodes(last)
        nodes(last) = nodes(1)
        parent = 1
        do while (parent <= (last-1)/2)
            child = 2*parent
            if (child < last-1) then
                if (direct_degree_greater(nodes(child+1), nodes(child), &
                    degree)) child = child+1
            end if
            if (.not.direct_degree_greater(nodes(child), value, degree)) exit
            nodes(parent) = nodes(child)
            parent = child
        end do
        nodes(parent) = value
    end do
end subroutine

! ------------------------------------------------------------------------------
pure function direct_degree_greater(i, j, degree) result(greater)
    !! Compare structural degree keys with a deterministic index tie-breaker.
    integer, intent(in) :: i
        !! First vertex.
    integer, intent(in) :: j
        !! Second vertex.
    integer(int64), intent(in), dimension(:) :: degree
        !! Degree keys.
    logical :: greater
        !! True if I sorts after J.
    greater = degree(i) > degree(j)
    if (degree(i) == degree(j)) greater = i > j
end function

! ------------------------------------------------------------------------------
integer function direct_thread_count(work) result(threads)
    !! Select a team only when enough work exists and no team is active.
    integer, intent(in) :: work
        !! Number of stored entries to process.
    threads = 1
    if (omp_in_parallel()) return
    threads = min(omp_get_max_threads(), omp_get_thread_limit(), &
        max(1,work/50000))
end function

! ------------------------------------------------------------------------------
subroutine direct_factor(this, a, flag)
    !! Refactor values with an exactly matching analyzed CSR layout. Any
    !! failure invalidates previous factors but preserves the analysis.
    class(sparse_direct_solver), intent(inout) :: this
        !! Previously analyzed solver.
    class(csr_matrix), intent(in) :: a
        !! Matrix with identical row pointers and column order to analysis.
    integer, intent(out) :: flag
        !! LA_NO_ERROR, a validation status, LA_MATRIX_FORMAT_ERROR for a
        !! changed or nonsymmetric pattern/values, LA_SINGULAR_MATRIX_ERROR
        !! for LU, LA_POSITIVE_DEFINITE_ERROR for Cholesky, or an index,
        !! allocation, or numerical error.
    integer :: n, i, ierr, threads
    this%factored = .false.
    flag = LA_NOT_INITIALIZED_ERROR
    if (.not.this%analyzed) return
    flag = validate_csr_storage(a)
    if (flag /= LA_NO_ERROR) return
    n = size(this%original, 1)
    flag = LA_MATRIX_FORMAT_ERROR
    if (size(a, 1) /= n .or. size(a, 2) /= n) return
    if (size(a%values) /= size(this%original%values)) return
    if (any(a%row_indices /= this%original%row_indices)) return
    if (any(a%column_indices /= this%original%column_indices)) return
    if (this%positive_definite) then
        flag = direct_symmetric(a)
        if (flag /= LA_NO_ERROR) return
    end if
    threads = direct_thread_count(size(a%values))
    if (threads > 1) then
        !$omp parallel do default(shared) private(i) schedule(static) &
        !$omp num_threads(threads)
        do i = 1, size(a%values)
            this%ordered%values(i) = a%values(this%source_index(i))
        end do
        !$omp end parallel do
    else
        do i = 1, size(a%values)
            this%ordered%values(i) = a%values(this%source_index(i))
        end do
    end if
    if (this%positive_definite) then
        call direct_cholesky_factor(this, flag)
        if (flag /= LA_NO_ERROR) return
    else
        call sparse_lu_factor(n, this%ordered%values, &
            this%ordered%column_indices, this%ordered%row_indices, &
            this%pivot_threshold, this%factors, ierr)
        if (ierr < 0) then
            flag = LA_OUT_OF_MEMORY_ERROR
            return
        else if (ierr > 0) then
            flag = LA_SINGULAR_MATRIX_ERROR
            return
        end if
        if (.not.all(ieee_is_finite(this%factors%l_values)) .or. &
            .not.all(ieee_is_finite(this%factors%u_values))) then
            flag = LA_INVALID_OPERATION_ERROR
            return
        end if
    end if
    this%original%values = a%values
    this%factored = .true.
    flag = LA_NO_ERROR
end subroutine

! ------------------------------------------------------------------------------
subroutine direct_solve(this, b, x, flag)
    !! Solve the original system with prepared factors and fixed refinement.
    !! On failure X is filled with NaNs and FLAG is nonzero.
    class(sparse_direct_solver), intent(in) :: this
        !! Factored solver; not modified and safe for independent calls.
    real(real64), intent(in), dimension(:) :: b
        !! Finite RHS, not overlapping X.
    real(real64), intent(out), dimension(:) :: x
        !! Caller-owned N-element solution.
    integer, intent(out) :: flag
        !! LA_NO_ERROR, an initialization/dimension/input error, or
        !! LA_INVALID_OPERATION_ERROR for nonfinite numerical results.
    real(real64), allocatable, dimension(:) :: rhs, work, residual
    integer :: n, step
    x = ieee_value(0.0d0, ieee_quiet_nan)
    flag = LA_NOT_INITIALIZED_ERROR
    if (.not.this%factored) return
    n = size(this%original, 1)
    flag = LA_MATRIX_DIMENSION_ERROR
    if (size(b) /= n .or. size(x) /= n) return
    flag = LA_INVALID_INPUT_ERROR
    if (.not.all(ieee_is_finite(b))) return
    allocate(rhs(n), work(n), residual(n))
    rhs = b(this%permutation)
    if (this%positive_definite) then
        call direct_cholesky_solve(this, rhs, work)
    else
        call sparse_lu_solve(this%factors, rhs, work)
    end if
    flag = LA_INVALID_OPERATION_ERROR
    if (.not.all(ieee_is_finite(work))) return
    x(this%permutation) = work
    do step = 1, this%refinement_steps
        call direct_residual(this%original, b, x, residual)
        if (.not.all(ieee_is_finite(residual))) then
            x = ieee_value(0.0d0, ieee_quiet_nan)
            return
        end if
        rhs = residual(this%permutation)
        if (this%positive_definite) then
            call direct_cholesky_solve(this, rhs, work)
        else
            call sparse_lu_solve(this%factors, rhs, work)
        end if
        if (.not.all(ieee_is_finite(work))) then
            x = ieee_value(0.0d0, ieee_quiet_nan)
            return
        end if
        x(this%permutation) = x(this%permutation) + work
        if (.not.all(ieee_is_finite(x))) then
            x = ieee_value(0.0d0, ieee_quiet_nan)
            return
        end if
    end do
    flag = LA_NO_ERROR
end subroutine

! ------------------------------------------------------------------------------
subroutine direct_residual(a, b, x, residual)
    !! Compute B-A*X with independent rows and guarded OpenMP.
    class(csr_matrix), intent(in) :: a
        !! Valid coefficient matrix.
    real(real64), intent(in), dimension(:) :: b
        !! Original right-hand side.
    real(real64), intent(in), dimension(:) :: x
        !! Current solution.
    real(real64), intent(out), dimension(:) :: residual
        !! Residual in caller-owned storage.
    integer :: i, p, threads
    real(real64) :: value
    threads = direct_thread_count(size(a%values))
    if (threads > 1) then
        !$omp parallel do default(shared) private(i,p,value) schedule(static) &
        !$omp num_threads(threads)
        do i = 1, size(b)
            value = b(i)
            do p = a%row_indices(i), a%row_indices(i+1)-1
                value = value-a%values(p)*x(a%column_indices(p))
            end do
            residual(i) = value
        end do
        !$omp end parallel do
    else
        do i = 1, size(b)
            value = b(i)
            do p = a%row_indices(i), a%row_indices(i+1)-1
                value = value-a%values(p)*x(a%column_indices(p))
            end do
            residual(i) = value
        end do
    end if
end subroutine

! ------------------------------------------------------------------------------
pure function direct_is_analyzed(this) result(ready)
    !! Query whether pattern analysis is available.
    class(sparse_direct_solver), intent(in) :: this
        !! Solver to inspect.
    logical :: ready
        !! True after successful analysis.
    ready = this%analyzed
end function

! ------------------------------------------------------------------------------
pure function direct_is_factored(this) result(ready)
    !! Query whether numerical factors are available.
    class(sparse_direct_solver), intent(in) :: this
        !! Solver to inspect.
    logical :: ready
        !! True after successful numerical factorization.
    ready = this%factored
end function

! ------------------------------------------------------------------------------
pure function direct_factor_nonzeros(this) result(nnz)
    !! Count stored L entries for Cholesky, or L and U entries for LU.
    class(sparse_direct_solver), intent(in) :: this
        !! Solver to inspect.
    integer(int64) :: nnz
        !! Factor entries, or zero when numerical factors are unavailable.
    nnz = 0
    if (.not.this%factored) return
    if (this%positive_definite) then
        nnz = size(this%chol_values,kind=int64)
    else
        nnz = size(this%factors%l_values,kind=int64) + &
            size(this%factors%u_values,kind=int64)
    end if
end function

! ------------------------------------------------------------------------------
function csr_solve_sparse_direct(a, b, droptol) result(x)
    !! Solves the CSR system with a native sparse LU factorization using
    !! threshold partial pivoting, followed by one step of iterative
    !! refinement on the residual. The refinement step reduces the error
    !! left by pivot growth and by poorly scaled rows and columns.
    !! Singular matrices yield NaNs; invalid input uses ERROR STOP.
    class(csr_matrix), intent(in) :: a
        !! Nonempty N-by-N real coefficient matrix in valid CSR format.
    real(real64), intent(in), dimension(:) :: b
        !! N-element right-hand side, not modified.
    real(real64), intent(in), optional :: droptol
        !! Pivot threshold in (0,1]; default 1, which is full partial
        !! pivoting. The diagonal is kept as pivot when its magnitude is at
        !! least this fraction of the largest candidate in its column, which
        !! trades a little stability for less fill. The name is retained for
        !! compatibility with existing callers.
    real(real64), allocatable, dimension(:) :: x
        !! N-element solution of A * X = B. Inputs are preserved; a singular
        !! matrix yields NaNs.

    ! Local Variables
    integer :: n, flag
    real(real64) :: tol
    type(sparse_direct_solver) :: solver

    ! Initialization
    if (present(droptol)) then
        tol = droptol
    else
        tol = 1.0d0
    end if
    n = size(a, 1)
    allocate(x(n))

    ! Input Checking
    if (n /= size(a, 2)) then
        error stop 1
    end if
    if (size(b) /= n) then
        error stop 2
    end if
    if (.not.all(ieee_is_finite(b))) error stop LA_INVALID_INPUT_ERROR
    call solver%analyze(a, flag, pivot_threshold=tol)
    if (flag /= LA_NO_ERROR) error stop flag
    call solver%factor(a, flag)
    if (flag == LA_SINGULAR_MATRIX_ERROR) then
        x = ieee_value(0.0d0, ieee_quiet_nan)
        return
    end if
    if (flag /= LA_NO_ERROR) error stop flag
    call solver%solve(b, x, flag)
    if (flag /= LA_NO_ERROR) error stop flag
end function

! ******************************************************************************
! MSR ROUTINES
! ------------------------------------------------------------------------------
! TO DO: MSR_GET_ELEMENT

! ------------------------------------------------------------------------------
pure function msr_size(x, dim) result(rst)
    !! Returns the size of the specified dimension of an MSR matrix.
    class(msr_matrix), intent(in) :: x
        !! The MSR matrix.
    integer, intent(in) :: dim
        !! The dimension to return the size of.
    integer :: rst
        !! The size of the specified dimension.

    ! Process
    select case (dim)
    case (1)
        rst = x%m
    case (2)
        rst = x%n
    case default
        rst = 0
    end select
end function

! ------------------------------------------------------------------------------
pure function nonzero_count_msr(x) result(rst)
    !! Returns the number of non-zero elements in an MSR matrix.
    class(msr_matrix), intent(in) :: x
        !! The MSR matrix.
    integer :: rst
        !! The number of non-zero elements.

    ! Process
    rst = x%nnz
end function

! ------------------------------------------------------------------------------
pure function create_empty_msr_matrix(m, n, nnz) result(rst)
    !! Creates an empty MSR matrix.
    integer, intent(in) :: m
        !! The number of rows in the matrix.
    integer, intent(in) :: n
        !! The number of columns in the matrix.
    integer, intent(in) :: nnz
        !! The number of non-zero elements in the matrix.
    type(msr_matrix) :: rst
        !! The MSR matrix.

    ! Local Variables
    integer :: nelem, mn
    
    ! Input Checking
    if (m < 0) then
        error stop 1
    end if
    if (n < 0) then
        error stop 2
    end if
    if (nnz < 0) then
        error stop 3
    end if

    ! Allocation
    rst%m = m
    rst%n = n
    rst%nnz = nnz
    mn = min(m, n)
    nelem = m + 1 + nnz - mn
    allocate(rst%indices(nelem), source = 0)
    allocate(rst%values(nelem), source = 0.0d0)
end function

! ------------------------------------------------------------------------------
pure function csr_to_msr(a) result(rst)
    !! Converts a CSR matrix to an MSR matrix.
    class(csr_matrix), intent(in) :: a
        !! The CSR matrix to convert.
    type(msr_matrix) :: rst
        !! The MSR matrix.

    ! Local Variables
    integer :: m, n, nnz
    
    ! Initialization
    m = size(a, 1)
    n = size(a, 2)
    nnz = nonzero_count(a)

    ! Perform the conversion; the kernel sizes the MSR storage exactly
    call csr_to_msr_arrays(m, n, a%values, a%column_indices, &
        a%row_indices, rst%values, rst%indices)
    rst%m = m
    rst%n = n
    rst%nnz = nnz
end function

! ------------------------------------------------------------------------------
pure function msr_to_csr(a) result(rst)
    !! Converts an MSR matrix to a CSR matrix.
    class(msr_matrix), intent(in) :: a
        !! The MSR matrix to convert.
    type(csr_matrix) :: rst
        !! The CSR matrix.

    ! Local Variables
    integer :: m, n
    
    ! Initialization
    m = size(a, 1)
    n = size(a, 2)

    ! Process: the kernel drops structurally zero diagonal entries
    call msr_to_csr_arrays(m, n, a%values, a%indices, rst%values, &
        rst%column_indices, rst%row_indices)
    rst%n = n
end function

! ------------------------------------------------------------------------------
pure function dense_to_msr(a) result(rst)
    !! Converts a dense matrix to an MSR matrix.
    real(real64), intent(in), dimension(:,:) :: a
        !! The dense matrix to convert.
    type(msr_matrix) :: rst
        !! The MSR matrix.

    ! Local Variables
    type(csr_matrix) :: csr

    ! Convert to CSR, and then from CSR to MSR
    csr = dense_to_csr(a)

    ! Convert to MSR
    rst = csr_to_msr(csr)
end function

! ------------------------------------------------------------------------------
pure function msr_to_dense(a) result(x)
    !! Converts an MSR matrix to a dense matrix.
    class(msr_matrix), intent(in) :: a
        !! The MSR matrix to convert.
    real(real64), allocatable, dimension(:,:) :: x
        !! The dense matrix.

    ! Local Variables
    integer :: m, n
    type(csr_matrix) :: csr
    
    ! Initialization
    m = size(a, 1)
    n = size(a, 2)

    ! Process
    csr = msr_to_csr(a)
    x = csr_to_dense(csr)
end function

! ------------------------------------------------------------------------------
pure subroutine msr_assign_to_dense(dense, msr)
    !! Assigns an MSR matrix to a dense matrix.
    real(real64), intent(out), dimension(:,:) :: dense
        !! The dense matrix.
    class(msr_matrix), intent(in) :: msr
        !! The MSR matrix.

    ! Process
    dense = msr_to_dense(msr)
end subroutine

! ------------------------------------------------------------------------------
pure subroutine dense_assign_to_msr(msr, dense)
    !! Assigns a dense matrix to an MSR matrix.
    type(msr_matrix), intent(out) :: msr
        !! The MSR matrix.
    real(real64), intent(in), dimension(:,:) :: dense
        !! The dense matrix.

    ! Process
    msr = dense_to_msr(dense)
end subroutine

! ------------------------------------------------------------------------------
pure subroutine csr_assign_to_msr(msr, csr)
    !! Assigns a CSR matrix to an MSR matrix.
    type(msr_matrix), intent(out) :: msr
        !! The MSR matrix.
    class(csr_matrix), intent(in) :: csr
        !! The CSR matrix.

    ! Process
    msr = csr_to_msr(csr)
end subroutine

! ------------------------------------------------------------------------------
pure subroutine msr_assign_to_csr(csr, msr)
    !! Assigns an MSR matrix to a CSR matrix.
    type(csr_matrix), intent(out) :: csr
        !! The CSR matrix.
    class(msr_matrix), intent(in) :: msr
        !! The MSR matrix.

    ! Process
    csr = msr_to_csr(msr)
end subroutine

! ------------------------------------------------------------------------------
pure function create_csr_matrix(m, n, rows, cols, vals) result(rst)
    !! Creates a CSR matrix from the input data.
    integer, intent(in) :: m
        !! The number of rows in the matrix.
    integer, intent(in) :: n
        !! The number of columns in the matrix.
    integer, intent(in), dimension(:) :: rows
        !! The row indices.
    integer, intent(in), dimension(:) :: cols
        !! The column indices.
    real(real64), intent(in), dimension(:) :: vals
        !! The values.
    type(csr_matrix) :: rst
        !! The CSR matrix.

    ! Local Variables
    integer :: i, nnz
    
    ! Initialization
    nnz = size(rows)

    ! Input Checking
    if (m < 0) then
        error stop 1
    end if
    if (n < 0) then
        error stop 2
    end if
    if (size(cols) /= nnz .or. size(vals) /= nnz) then
        error stop 5
    end if
    do i = 1, nnz
        if (rows(i) < 1 .or. rows(i) > m) then
            error stop 3
        end if
        if (cols(i) < 1 .or. cols(i) > n) then
            error stop 4
        end if
    end do

    ! Convert the triplets to CSR storage and record the column count
    call coo_to_csr_arrays(m, rows, cols, vals, rst%values, &
        rst%column_indices, rst%row_indices)
    rst%n = n
end function

! ******************************************************************************
! ITERATIVE SOLVERS
! ------------------------------------------------------------------------------
! Additional References:
! - https://www.diva-portal.org/smash/get/diva2:360739/FULLTEXT01.pdf
pure function csr_gmres_size(this, dim) result(rst)
    !! Returns the order of the square CSR operator.
    class(csr_gmres_operator), intent(in) :: this
        !! The operator adapter.
    integer, intent(in) :: dim
        !! Dimension query; the operator is square, so either value is N.
    integer :: rst
        !! The order of the operator.
    rst = this%n
end function

! ------------------------------------------------------------------------------
subroutine csr_gmres_apply(this, x, y)
    !! Computes Y = A*X from the stored CSR arrays by row-wise accumulation.
    class(csr_gmres_operator), intent(in) :: this
        !! The operator adapter.
    real(real64), intent(in), dimension(:) :: x
        !! The N-element input vector.
    real(real64), intent(out), dimension(:) :: y
        !! The N-element product.
    integer :: i, p
    integer :: nnz

    nnz = this%matrix%row_indices(this%n+1) - 1
    ! Rows are independent, so each thread owns a disjoint set of Y entries
    !$omp parallel do default(shared) private(i, p) schedule(static) &
    !$omp if(nnz >= omp_min_nnz)
    do i = 1, this%n
        y(i) = 0.0d0
        do p = this%matrix%row_indices(i), this%matrix%row_indices(i+1) - 1
            y(i) = y(i) + this%matrix%values(p) * &
                x(this%matrix%column_indices(p))
        end do
    end do
    !$omp end parallel do
end subroutine

! ------------------------------------------------------------------------------
pure function msr_gmres_size(this, dim) result(rst)
    !! Returns the order of the square ILUT preconditioner.
    class(msr_gmres_preconditioner), intent(in) :: this
        !! The preconditioner adapter.
    integer, intent(in) :: dim
        !! Dimension query; the preconditioner is square, so either value is N.
    integer :: rst
        !! The order of the preconditioner.
    rst = this%n
end function

! ------------------------------------------------------------------------------
subroutine msr_gmres_apply(this, x, y)
    !! Applies the fixed ILUT approximate inverse by triangular solves.
    class(msr_gmres_preconditioner), intent(in) :: this
        !! The preconditioner adapter.
    real(real64), intent(in), dimension(:) :: x
        !! The N-element residual-like input.
    real(real64), intent(out), dimension(:) :: y
        !! The N-element approximate-inverse result.
    call msr_lu_solve_scheduled(this%n, x, y, this%factors%values, &
        this%factors%indices, this%upper_rows, this%sched)
end subroutine

! ------------------------------------------------------------------------------
function csr_pgmres_solver(a, lu, ju, b, im, tol, maxits, iout, min_parallel_work) result(x)
    !! Function form of [[pgmres_solve]], retaining the existing API.
    !! Invalid inputs and failure of the true-residual test use ERROR STOP.
    class(csr_matrix), intent(in) :: a
        !! Nonempty N-by-N coefficient matrix in valid CSR format.
    class(msr_matrix), intent(in) :: lu
        !! Prepared N-by-N ILUT preconditioner in MSR format.
    integer, intent(in) :: ju(:)
        !! N pointers to upper-factor rows in LU.
    real(real64), intent(in) :: b(:)
        !! N-element right-hand side, not modified.
    integer, intent(in), optional :: im
        !! Restart length in [1, N]; default MIN(N, 50).
    real(real64), intent(in), optional :: tol
        !! Finite relative residual tolerance at least EPSILON; default
        !! SQRT(EPSILON). Success requires NORM2(B-A*X) <= TOL*NORM2(B).
    integer, intent(in), optional :: maxits
        !! Positive budget for backend operator products; default 100.
    integer, intent(in), optional :: iout
        !! Output unit for iteration logs; nonpositive suppresses logs, default 0.
    integer, intent(in), optional :: min_parallel_work
        !! Nonnegative ILUT level work threshold, default 262144.
    real(real64), allocatable :: x(:)
        !! Computed N-element solution of the original system A * X = B.

    call csr_pgmres_solve(a, lu, ju, b, x, im, tol, maxits, iout, min_parallel_work = min_parallel_work)
end function

subroutine csr_pgmres_solve(a, lu, ju, b, x, im, tol, maxits, iout, flag, min_parallel_work)
    !! Solves A * X = B using right-preconditioned restarted GMRES, starting
    !! from zero. The incomplete factors are only a preconditioner; convergence
    !! is checked using the true residual of the original CSR system.
    class(csr_matrix), intent(in) :: a
        !! The nonempty N-by-N coefficient matrix in valid CSR format.
    class(msr_matrix), intent(in) :: lu
        !! Prepared N-by-N ILUT factors in MSR format, not modified.
    integer, intent(in), dimension(:) :: ju
        !! N pointers to the starts of the upper-factor rows in LU.
    real(real64), intent(in), dimension(:) :: b
        !! N-element right-hand side, not modified. A zero vector yields zero.
    integer, intent(in), optional :: im
        !! Restart length in [1, N]; default MIN(N, 50).
    integer, intent(in), optional :: maxits
        !! Positive budget for backend operator products, default 100. Includes
        !! restart residual products, but not the final wrapper residual check
        !! or preconditioner applications. Not a Krylov-step count.
    integer, intent(in), optional :: iout
        !! Accepted for API compatibility; the native solver prints nothing.
    real(real64), intent(in), optional :: tol
        !! Finite relative residual tolerance, at least machine epsilon;
        !! default SQRT(EPSILON). Success requires NORM2(B-A*X) <= TOL*NORM2(B).
    integer, intent(in), optional :: min_parallel_work
        !! Nonnegative ILUT level work threshold, default 262144. Zero disables
        !! the work threshold, but not the minimum width or runtime checks.
    integer, intent(out), optional :: flag
        !! LA_NO_ERROR on success; LA_CONVERGENCE_ERROR if iteration or the
        !! true-residual check fails. Invalid dimensions return
        !! LA_MATRIX_DIMENSION_ERROR or LA_MATRIX_NOT_SQUARE_ERROR; invalid
        !! controls or nonfinite CSR values/B return LA_INVALID_INPUT_ERROR.
        !! Krylov workspace overflow or allocation failure returns
        !! LA_OUT_OF_MEMORY_ERROR.
        !! Missing storage returns LA_NOT_INITIALIZED_ERROR; malformed CSR or
        !! MSR pointers/columns return LA_MATRIX_FORMAT_ERROR; singular or
        !! nonfinite factors return LA_SINGULAR_MATRIX_ERROR. If omitted,
        !! errors terminate with ERROR STOP, preserving the existing API.
    real(real64), intent(out), allocatable, dimension(:) :: x
        !! N-element solution on success, or final iterate on nonconvergence.
        !! Unallocated on input errors. Call-local workspace leaves A and LU
        !! unchanged; this does not assert reentrancy of external routines.

    ! Local Variables
    integer :: n, ierr, mit, krylov, matvecs, pre_applies, backend, gstatus, alloc_status
    real(real64) :: eps
    real(real64), allocatable, dimension(:) :: bc
    type(csr_gmres_operator) :: amat
    type(msr_gmres_preconditioner) :: pre
    
    ! Initialization
    if (present(flag)) flag = LA_NO_ERROR
    n = size(a, 1)
    if (present(im)) then
        krylov = im
    else
        krylov = min(n, 50)
    end if
    if (present(tol)) then
        eps = tol
    else
        eps = sqrt(epsilon(eps))
    end if
    if (present(maxits)) then
        mit = maxits
    else
        mit = 100
    end if

    ! Input Checking
    ierr = LA_NO_ERROR
    if (size(a, 2) /= n) then
        ierr = LA_MATRIX_NOT_SQUARE_ERROR
    else if (size(lu, 1) /= n .or. size(lu, 2) /= n .or. &
        size(b) /= n .or. size(ju) /= n) then
        ierr = LA_MATRIX_DIMENSION_ERROR
    else if (n < 1 .or. .not.ieee_is_finite(eps)) then
        ierr = LA_INVALID_INPUT_ERROR
    else if (eps < epsilon(eps) .or. mit < 1 .or. &
        krylov < 1 .or. krylov > n) then
        ierr = LA_INVALID_INPUT_ERROR
    else if (.not.all(ieee_is_finite(b))) then
        ierr = LA_INVALID_INPUT_ERROR
    end if
    if (present(min_parallel_work)) then
        if (ierr == LA_NO_ERROR .and. min_parallel_work < 0) ierr = LA_INVALID_INPUT_ERROR
    end if
    if (ierr == LA_NO_ERROR) ierr = validate_csr_storage(a)
    if (ierr == LA_NO_ERROR) ierr = validate_msr_lu(lu, ju)
    if (ierr /= LA_NO_ERROR) then
        if (present(flag)) then
            flag = ierr
            return
        end if
        error stop ierr
    end if

    ! Memory Allocation
    allocate(x(n), source = 0.0d0, stat = alloc_status)
    if (alloc_status /= 0) then
        if (present(flag)) then
            flag = LA_OUT_OF_MEMORY_ERROR
            return
        end if
        error stop LA_OUT_OF_MEMORY_ERROR
    end if
    if (all(b == 0.0d0)) return

    ! Process: the native GMRES core applies the operator and ILUT through
    ! the private adapters, which hold copies of the fixed data.
    amat%n = n
    amat%matrix = a
    pre%n = n
    pre%factors = lu
    pre%upper_rows = ju
    call msr_schedule_arrays(n, lu%indices, ju, pre%sched, min_parallel_work)
    matvecs = 0
    pre_applies = 0
    call gmres_restarted(amat, b, x, eps * norm2(b), krylov, mit, .false., &
        pre, matvecs, pre_applies, backend, gstatus)
    if (gstatus == LA_OUT_OF_MEMORY_ERROR) then
        deallocate(x)
        if (present(flag)) then
            flag = gstatus
            return
        end if
        error stop LA_OUT_OF_MEMORY_ERROR
    end if
    bc = b - matmul(a, x)
    if (gstatus /= LA_NO_ERROR .or. &
        .not.all(ieee_is_finite(x)) .or. .not.all(ieee_is_finite(bc)) .or. &
        norm2(bc) > eps * norm2(b)) then
        if (present(flag)) then
            flag = LA_CONVERGENCE_ERROR
            return
        end if
        error stop LA_CONVERGENCE_ERROR
    end if
end subroutine

! ------------------------------------------------------------------------------
end module
