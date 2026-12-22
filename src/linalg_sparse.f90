! linalg_sparse.f90
! SPDX-License-Identifier: MIT
module linalg_sparse
    !! Provides sparse matrix types, conversions, arithmetic, and iterative or direct solvers.
    use iso_fortran_env, only : real64, int64
    use omp_lib, only : omp_in_parallel, omp_get_max_threads, &
        omp_get_thread_limit, omp_get_thread_num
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
    use linalg_nested_dissection, only : nested_dissection_order
    use linalg_sparse_cholesky, only : sparse_cholesky_factors, &
        cholesky_postorder, cholesky_symbolic, cholesky_factor, cholesky_solve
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
    public :: csr_matmul_checked
    public :: csr_indexed_matmul_checked
    public :: operator(+)
    public :: operator(-)
    public :: operator(*)
    public :: operator(/)
    public :: assignment(=)
    public :: transpose
    public :: csr_transpose_checked
    public :: sparse_direct_solve
    public :: sparse_direct_solver
    public :: sparse_direct_diagnostics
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
type :: sparse_direct_diagnostics
    !! Symbolic Cholesky fill and the most recent checked failure location.
    integer(int64) :: factor_entries = 0_int64
        !! Predicted lower-factor entries when FILL_AVAILABLE is true. Padding
        !! that completes the dense panels is not counted.
    integer(int64) :: factor_index_bytes = 0_int64
        !! Estimated index bytes when STORAGE_ESTIMATE_AVAILABLE is true.
    integer(int64) :: factor_value_bytes = 0_int64
        !! Estimated value bytes, including panel padding, when
        !! STORAGE_ESTIMATE_AVAILABLE is true.
    logical :: fill_available = .false.
        !! Whether symbolic counting completed.
    logical :: storage_estimate_available = .false.
        !! Whether both factor payload estimates fit in int64.
    logical :: parallel_factor = .false.
        !! Whether the most recent Cholesky factorization ran in parallel.
    character(len=80) :: failure = ''
        !! Most recent checked Cholesky failure, or blank.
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
    type(sparse_cholesky_factors) :: cholesky
        !! Supernodal Cholesky factor of the permuted matrix.
    integer, allocatable, dimension(:) :: permutation, source_index
        !! New-to-original unknown mapping and original entry positions.
    real(real64) :: pivot_threshold = 1.0d0
        !! Threshold partial pivoting parameter.
    integer :: refinement_steps = 1
        !! Number of correction solves performed after the initial solve.
    real(real64) :: symmetry_tolerance = -1.0d0
        !! Accepted asymmetry relative to the largest entry, or negative to
        !! compare each pair of entries to roundoff.
    logical :: analyzed = .false.
        !! The ordering and entry mapping have been constructed.
    logical :: factored = .false.
        !! The current numerical factors are usable.
    logical :: positive_definite = .false.
        !! Select Cholesky rather than general pivoted LU.
    type(sparse_direct_diagnostics) :: diagnostics
        !! Symbolic fill and most recent checked Cholesky failure.
contains
    procedure, public :: analyze => direct_analyze
    procedure, public :: factor => direct_factor
    procedure, public :: solve => direct_solve
    procedure, public :: is_analyzed => direct_is_analyzed
    procedure, public :: is_factored => direct_is_factored
    procedure, public :: factor_nonzeros => direct_factor_nonzeros
    procedure, public :: get_diagnostics => direct_get_diagnostics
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
pure subroutine csr_matmul_checked(a, b, product, flag)
    !! Multiply valid CSR matrices directly into PRODUCT. Storage validity is
    !! a caller requirement, and PRODUCT must not alias either input. On
    !! failure PRODUCT is uninitialized.
    class(csr_matrix), intent(in) :: a
        !! Left operand.
    class(csr_matrix), intent(in) :: b
        !! Right operand, with as many rows as A has columns.
    type(csr_matrix), intent(out) :: product
        !! Product owning its CSR arrays on success.
    integer, intent(out) :: flag
        !! LA_NO_ERROR, LA_MATRIX_DIMENSION_ERROR, or
        !! LA_OUT_OF_MEMORY_ERROR for allocation or CSR pointer capacity.
    integer :: m, n, k

    m = size(a, 1)
    k = size(a, 2)
    n = size(b, 2)
    flag = LA_MATRIX_DIMENSION_ERROR
    if (size(b, 1) /= k) return
    call csr_product_arrays(m, k, n, a%values, a%column_indices, &
        a%row_indices, b%values, b%column_indices, b%row_indices, &
        product%values, product%column_indices, product%row_indices, flag)
    if (flag == LA_NO_ERROR) product%n = n
end subroutine

! ------------------------------------------------------------------------------
pure subroutine csr_indexed_matmul_checked(values, columns, rows, &
    value_indices, b, product, flag)
    !! Multiply a CSR matrix whose values are referenced by VALUE_INDICES.
    !! All input arrays must describe valid compatible CSR storage, and
    !! PRODUCT must not alias an input. Failure leaves PRODUCT uninitialized.
    real(real64), intent(in), dimension(:) :: values
        !! Value pool for the left operand.
    integer, intent(in), dimension(:) :: columns
        !! Column indices of the left operand.
    integer, intent(in), dimension(:) :: rows
        !! One-based row pointers of the left operand.
    integer, intent(in), dimension(:) :: value_indices
        !! Index into VALUES for each entry of the left operand.
    class(csr_matrix), intent(in) :: b
        !! Right operand, with compatible dimensions.
    type(csr_matrix), intent(out) :: product
        !! Product owning its CSR arrays on success.
    integer, intent(out) :: flag
        !! LA_NO_ERROR or LA_OUT_OF_MEMORY_ERROR for allocation or capacity.
    integer :: m, n, k

    m = size(rows)-1
    k = size(b, 1)
    n = size(b, 2)
    call csr_product_arrays(m, k, n, values, columns, rows, b%values, &
        b%column_indices, b%row_indices, product%values, &
        product%column_indices, product%row_indices, flag, value_indices)
    if (flag == LA_NO_ERROR) product%n = n
end subroutine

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
    integer :: flag

    call csr_transpose_checked(a, rst, flag)
    if (flag /= LA_NO_ERROR) error stop 'CSR transpose allocation failed'
end function

! ------------------------------------------------------------------------------
pure subroutine csr_transpose_checked(a, transposed, flag)
    !! Transpose valid CSR storage directly into TRANSPOSED. Storage validity
    !! is a caller requirement, and TRANSPOSED must not alias A. On failure
    !! TRANSPOSED is uninitialized.
    class(csr_matrix), intent(in) :: a
        !! Matrix to transpose.
    type(csr_matrix), intent(out) :: transposed
        !! Transpose owning its CSR arrays on success.
    integer, intent(out) :: flag
        !! LA_NO_ERROR or LA_OUT_OF_MEMORY_ERROR.
    integer :: m, n

    m = size(a, 1)
    n = size(a, 2)
    call csr_transpose_arrays(m, n, a%values, a%column_indices, &
        a%row_indices, transposed%values, transposed%column_indices, &
        transposed%row_indices, flag)
    if (flag == LA_NO_ERROR) transposed%n = m
end subroutine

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
    refinement_steps, matrix_type, permutation, symmetry_tolerance, nodes)
    !! Analyze a CSR pattern and cache a symmetric permutation. The orderings
    !! are heuristics, not fill or memory guarantees.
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
        !! 'natural' (default), 'rcm', 'nd' for nested dissection with
        !! breadth-first separators, or 'mlnd' for multilevel nested
        !! dissection, which takes longer but usually has less fill,
        !! especially on finite-element meshes.
    real(real64), intent(in), optional :: pivot_threshold
        !! Finite threshold in (0,1]; defaults to full partial pivoting.
    integer, intent(in), optional :: refinement_steps
        !! Nonnegative number of correction solves; defaults to one.
    character(len=*), intent(in), optional :: matrix_type
        !! 'general' (default) or 'positive_definite' for Cholesky.
    integer, optional, intent(in), dimension(:) :: permutation
        !! One-based new-to-original permutation of 1 through matrix order;
        !! must have matrix-order entries and cannot be combined with ORDERING.
    real(real64), intent(in), optional :: symmetry_tolerance
        !! Largest accepted difference between mirrored entries of an SPD
        !! matrix, relative to its largest entry; finite and nonnegative. By
        !! default each pair must match to about 100 machine epsilons of its
        !! own size. Kept for later factorizations; not valid for 'general'.
    integer, optional, intent(in), dimension(:) :: nodes
        !! Positive mesh-node number of each row, with any numbering; valid
        !! only for 'mlnd'. Rows with the same column indices are always
        !! ordered together. Supply this when rows of one node differ, for
        !! example because zero coefficients are not stored.
    type(csr_matrix) :: empty_matrix
    type(sparse_lu_factors) :: empty_factors
    type(sparse_cholesky_factors) :: empty_cholesky
    integer, allocatable, dimension(:) :: inverse
    integer :: n, nnz, i, j, p, q, threads
    character(len=7) :: method

    this%analyzed = .false.
    this%factored = .false.
    this%positive_definite = .false.
    this%diagnostics = sparse_direct_diagnostics()
    this%original = empty_matrix
    this%ordered = empty_matrix
    this%factors = empty_factors
    if (allocated(this%permutation)) deallocate(this%permutation)
    if (allocated(this%source_index)) deallocate(this%source_index)
    this%cholesky = empty_cholesky
    this%pivot_threshold = 1.0d0
    this%refinement_steps = 1
    this%symmetry_tolerance = -1.0d0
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
        if (present(symmetry_tolerance)) then
            flag = LA_INVALID_INPUT_ERROR
            if (.not.ieee_is_finite(symmetry_tolerance)) return
            if (symmetry_tolerance < 0.0d0) return
            this%symmetry_tolerance = symmetry_tolerance
        end if
        flag = direct_symmetric(a, this%symmetry_tolerance)
        if (flag /= LA_NO_ERROR) return
    else if (present(symmetry_tolerance)) then
        flag = LA_INVALID_INPUT_ERROR
        return
    end if
    if (present(ordering)) then
        if (present(permutation)) then
            flag = LA_INVALID_INPUT_ERROR
            return
        end if
        if (ordering /= 'natural' .and. ordering /= 'rcm' .and. &
            ordering /= 'nd' .and. ordering /= 'mlnd') then
            flag = LA_INVALID_INPUT_ERROR
            return
        end if
        method = ordering
    end if
    if (present(nodes)) then
        flag = LA_INVALID_INPUT_ERROR
        if (method /= 'mlnd' .or. size(nodes) /= n) return
        if (any(nodes < 1)) return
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
    if (present(permutation)) then
        flag = LA_INVALID_INPUT_ERROR
        if (size(permutation) /= n) return
        inverse = 0
        do i = 1, n
            j = permutation(i)
            if (j < 1 .or. j > n) return
            if (inverse(j) /= 0) return
            inverse(j) = i
        end do
        this%permutation = permutation
    else if (method == 'rcm') then
        call direct_rcm_order(a, this%permutation)
    else if (method == 'nd') then
        call direct_nd_order(a, this%permutation)
    else if (method == 'mlnd') then
        call nested_dissection_order(a%row_indices, a%column_indices, &
            this%permutation, nodes)
    else
        this%permutation = [(i, i=1,n)]
    end if
    do i = 1, n
        inverse(this%permutation(i)) = i
    end do
    if (this%positive_definite) then
        call cholesky_postorder(a%row_indices, a%column_indices, &
            this%permutation, inverse, flag)
        if (flag /= LA_NO_ERROR) then
            this%diagnostics%failure = 'elimination tree allocation'
            return
        end if
    end if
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
subroutine direct_nd_order(a, permutation)
    !! Recursively bisect the undirected graph with breadth-first separators.
    !! Components are ordered independently; small or poorly balanced
    !! subgraphs retain their input order.
    class(csr_matrix), intent(in) :: a
        !! Valid square CSR matrix.
    integer, intent(out), dimension(:) :: permutation
        !! New-to-original vertex mapping.
    type(csr_matrix) :: at
    integer, allocatable, dimension(:) :: nodes, member, distance, queue
    integer :: n, i, output

    n = size(a, 1)
    at = transpose(a)
    allocate(nodes(n), member(n), distance(n), queue(n))
    nodes = [(i, i=1,n)]
    member = 0
    output = 0
    call direct_nd_partition(a, at, nodes, permutation, output, &
        member, distance, queue)
end subroutine

! ------------------------------------------------------------------------------
recursive subroutine direct_nd_partition(a, at, nodes, permutation, output, &
    member, distance, queue)
    !! Order disconnected components and then split a connected subgraph.
    class(csr_matrix), intent(in) :: a
        !! Original graph.
    class(csr_matrix), intent(in) :: at
        !! Transposed graph.
    integer, intent(inout), dimension(:) :: nodes
        !! Vertices in the current induced subgraph.
    integer, intent(inout), dimension(:) :: permutation
        !! Completed portions of the permutation.
    integer, intent(inout) :: output
        !! Number of vertices already ordered.
    integer, intent(inout), dimension(:) :: member
        !! Membership workspace.
    integer, intent(inout), dimension(:) :: distance
        !! Breadth-first distance workspace.
    integer, intent(inout), dimension(:) :: queue
        !! Breadth-first queue workspace.
    integer, allocatable, dimension(:) :: ends, counts, temporary
    integer :: n, i, j, tail, components, first, last, root, maxlevel
    integer :: level, left, right, best, best_score, score, separator

    n = size(nodes)
    if (n <= 32) then
        permutation(output+1:output+n) = nodes
        output = output+n
        return
    end if
    member(nodes) = 1
    distance(nodes) = -1
    allocate(ends(n))
    tail = 0
    components = 0
    do i = 1, n
        root = nodes(i)
        if (distance(root) >= 0) cycle
        call direct_nd_bfs(a, at, root, member, distance, queue, tail)
        components = components+1
        ends(components) = tail
    end do
    nodes = queue(:n)
    if (components > 1) then
        member(nodes) = 0
        first = 1
        do i = 1, components
            last = ends(i)
            call direct_nd_partition(a, at, nodes(first:last), permutation, &
                output, member, distance, queue)
            first = last+1
        end do
        return
    end if
    deallocate(ends)
    root = nodes(n)
    distance(nodes) = -1
    tail = 0
    call direct_nd_bfs(a, at, root, member, distance, queue, tail)
    maxlevel = maxval(distance(nodes))
    allocate(counts(0:maxlevel), source=0)
    do i = 1, n
        counts(distance(nodes(i))) = counts(distance(nodes(i)))+1
    end do
    left = 0
    best = -1
    best_score = n
    do level = 0, maxlevel
        right = n-left-counts(level)
        score = max(left, right)
        if (left > 0 .and. right > 0 .and. score < best_score) then
            best = level
            best_score = score
        end if
        left = left+counts(level)
    end do
    if (best < 0 .or. n-best_score-counts(max(0,best)) < n/16) then
        member(nodes) = 0
        permutation(output+1:output+n) = nodes
        output = output+n
        return
    end if
    left = sum(counts(:best-1))
    separator = counts(best)
    allocate(temporary(n))
    i = 0
    j = left
    tail = n-separator
    do level = 1, n
        root = nodes(level)
        if (distance(root) < best) then
            i = i+1
            temporary(i) = root
        else if (distance(root) > best) then
            j = j+1
            temporary(j) = root
        else
            tail = tail+1
            temporary(tail) = root
        end if
    end do
    nodes = temporary
    deallocate(temporary, counts)
    member(nodes) = 0
    ! A complete BFS level separates the two sides. Ordering it last makes
    ! their elimination subtrees independent.
    call direct_nd_partition(a, at, nodes(:left), permutation, output, &
        member, distance, queue)
    call direct_nd_partition(a, at, nodes(left+1:n-separator), permutation, &
        output, member, distance, queue)
    call direct_nd_partition(a, at, nodes(n-separator+1:), permutation, &
        output, member, distance, queue)
end subroutine

! ------------------------------------------------------------------------------
subroutine direct_nd_bfs(a, at, root, member, distance, queue, tail)
    !! Append one induced connected component to the queue.
    class(csr_matrix), intent(in) :: a
        !! Original graph.
    class(csr_matrix), intent(in) :: at
        !! Transposed graph.
    integer, intent(in) :: root
        !! Starting vertex.
    integer, intent(in), dimension(:) :: member
        !! Nonzero for vertices in the current subgraph.
    integer, intent(inout), dimension(:) :: distance
        !! Negative for unvisited vertices; otherwise their BFS distance.
    integer, intent(inout), dimension(:) :: queue
        !! Queue containing previously visited components and this component.
    integer, intent(inout) :: tail
        !! Last queue entry.
    integer :: head, vertex, p, neighbor

    head = tail+1
    tail = tail+1
    queue(tail) = root
    distance(root) = 0
    do while (head <= tail)
        vertex = queue(head)
        head = head+1
        do p = a%row_indices(vertex), a%row_indices(vertex+1)-1
            neighbor = a%column_indices(p)
            if (member(neighbor) == 0 .or. distance(neighbor) >= 0) cycle
            tail = tail+1
            queue(tail) = neighbor
            distance(neighbor) = distance(vertex)+1
        end do
        do p = at%row_indices(vertex), at%row_indices(vertex+1)-1
            neighbor = at%column_indices(p)
            if (member(neighbor) == 0 .or. distance(neighbor) >= 0) cycle
            tail = tail+1
            queue(tail) = neighbor
            distance(neighbor) = distance(vertex)+1
        end do
    end do
end subroutine

! ------------------------------------------------------------------------------
function direct_symmetric(a, tolerance) result(flag)
    !! Check symmetric storage and values within a tolerance.
    class(csr_matrix), intent(in) :: a
        !! Valid square CSR matrix.
    real(real64), intent(in) :: tolerance
        !! Accepted difference relative to the largest entry, or negative to
        !! compare each pair of entries to roundoff.
    integer :: flag
        !! LA_NO_ERROR or LA_MATRIX_FORMAT_ERROR.
    type(csr_matrix) :: at
    integer, allocatable, dimension(:) :: mark, slot
    integer :: n, i, p, j
    real(real64) :: left, right, largest, allowed
    n = size(a, 1)
    largest = maxval(abs(a%values))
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
            allowed = 0.5d0*tolerance*largest
            if (tolerance < 0.0d0) &
                allowed = 50.0d0*epsilon(0.0d0)*max(abs(left), abs(right))
            if (abs(left*0.5d0-right*0.5d0) > allowed) return
        end do
    end do
    flag = LA_NO_ERROR
end function

! ------------------------------------------------------------------------------
subroutine direct_cholesky_analyze(this, flag)
    !! Construct the supernodal lower-factor structure and its diagnostics.
    class(sparse_direct_solver), intent(inout) :: this
        !! Solver with a postordered CSR pattern.
    integer, intent(out) :: flag
        !! LA_NO_ERROR or LA_OUT_OF_MEMORY_ERROR.
    integer(int64) :: index_bytes, value_bytes

    call cholesky_symbolic(this%ordered%row_indices, &
        this%ordered%column_indices, this%cholesky, flag, &
        this%diagnostics%failure)
    this%diagnostics%factor_entries = this%cholesky%entries
    this%diagnostics%fill_available = this%cholesky%entries > 0_int64
    if (flag /= LA_NO_ERROR) return
    index_bytes = int(storage_size(0)/8,int64)
    value_bytes = int(storage_size(0.0d0)/8,int64)
    if (this%cholesky%storage > huge(value_bytes)/value_bytes) return
    this%diagnostics%factor_index_bytes = this%cholesky%indices*index_bytes
    this%diagnostics%factor_value_bytes = this%cholesky%storage*value_bytes
    this%diagnostics%storage_estimate_available = .true.
end subroutine

! ------------------------------------------------------------------------------
subroutine direct_cholesky_factor(this, flag)
    !! Numerically factor the ordered SPD matrix using its symbolic pattern.
    class(sparse_direct_solver), intent(inout) :: this
        !! Analyzed solver with current ordered coefficients.
    integer, intent(out) :: flag
        !! LA_NO_ERROR, LA_POSITIVE_DEFINITE_ERROR, or LA_OUT_OF_MEMORY_ERROR.
    integer :: threads

    threads = 1
    if (.not.omp_in_parallel()) &
        threads = min(omp_get_max_threads(), omp_get_thread_limit())
    call cholesky_factor(this%ordered%row_indices, &
        this%ordered%column_indices, this%ordered%values, this%cholesky, &
        threads, this%diagnostics%parallel_factor, flag, &
        this%diagnostics%failure)
end subroutine

! ------------------------------------------------------------------------------
subroutine direct_apply_factors(this, b, x, flag)
    !! Solve with the prepared factors in ordered coordinates.
    class(sparse_direct_solver), intent(in) :: this
        !! Solver with numerical factors.
    real(real64), intent(in), dimension(:) :: b
        !! Ordered right-hand side.
    real(real64), intent(out), contiguous, dimension(:) :: x
        !! Ordered solution.
    integer, intent(out) :: flag
        !! LA_NO_ERROR, LA_INVALID_OPERATION_ERROR for a nonfinite solution, or
        !! LA_OUT_OF_MEMORY_ERROR.
    if (this%positive_definite) then
        x = b
        call cholesky_solve(this%cholesky, x, flag)
        if (flag /= LA_NO_ERROR) return
    else
        call sparse_lu_solve(this%factors, b, x)
    end if
    flag = LA_NO_ERROR
    if (.not.all(ieee_is_finite(x))) flag = LA_INVALID_OPERATION_ERROR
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
subroutine direct_factor(this, a, flag, compact_workspace)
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
    logical, optional, intent(in) :: compact_workspace
        !! Accepted for compatibility and ignored. The factorization no longer
        !! needs the workspace that this option reduced.
    integer :: n, i, ierr, threads
    this%factored = .false.
    this%diagnostics%failure = ''
    this%diagnostics%parallel_factor = .false.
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
        flag = direct_symmetric(a, this%symmetry_tolerance)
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
        !! LA_INVALID_OPERATION_ERROR for nonfinite numerical results, or
        !! LA_OUT_OF_MEMORY_ERROR.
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
    call direct_apply_factors(this, rhs, work, flag)
    if (flag /= LA_NO_ERROR) return
    x(this%permutation) = work
    do step = 1, this%refinement_steps
        call direct_residual(this%original, b, x, residual)
        flag = LA_INVALID_OPERATION_ERROR
        if (.not.all(ieee_is_finite(residual))) then
            x = ieee_value(0.0d0, ieee_quiet_nan)
            return
        end if
        rhs = residual(this%permutation)
        call direct_apply_factors(this, rhs, work, flag)
        if (flag /= LA_NO_ERROR) then
            x = ieee_value(0.0d0, ieee_quiet_nan)
            return
        end if
        x(this%permutation) = x(this%permutation) + work
        if (.not.all(ieee_is_finite(x))) then
            flag = LA_INVALID_OPERATION_ERROR
            x = ieee_value(0.0d0, ieee_quiet_nan)
            return
        end if
    end do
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
pure function direct_get_diagnostics(this) result(info)
    !! Return symbolic Cholesky fill and the last checked failure location.
    class(sparse_direct_solver), intent(in) :: this
        !! Solver whose diagnostic state is queried.
    type(sparse_direct_diagnostics) :: info
        !! Diagnostic snapshot; fill is valid only when FILL_AVAILABLE is true.
    info = this%diagnostics
end function

! ------------------------------------------------------------------------------
pure function direct_factor_nonzeros(this) result(nnz)
    !! Count L entries for Cholesky, or L and U entries for LU. Padding in the
    !! dense Cholesky panels is not counted.
    class(sparse_direct_solver), intent(in) :: this
        !! Solver to inspect.
    integer(int64) :: nnz
        !! Factor entries, or zero when numerical factors are unavailable.
    nnz = 0
    if (.not.this%factored) return
    if (this%positive_definite) then
        nnz = this%cholesky%entries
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
