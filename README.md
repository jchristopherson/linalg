# linalg
A linear algebra library that provides a user-friendly interface to several BLAS and LAPACK routines.  The examples below provide an illustration of just how simple it is to perform a few common linear algebra operations.

## Status
![Build Status](https://github.com/jchristopherson/linalg/actions/workflows/cmake.yml/badge.svg)
[![Actions Status](https://github.com/jchristopherson/linalg/workflows/fpm/badge.svg)](https://github.com/jchristopherson/linalg/actions)

## Capabilities

| Area | Capabilities |
| --- | --- |
| Dense factorizations | LU, Cholesky, QR, LQ, and RZ factorization routines |
| Linear systems | Direct solves, least-squares solutions, matrix inversion, and Moore-Penrose pseudoinverses |
| Spectral analysis | Singular value decomposition, and standard and generalized eigenvalue problems |
| Sparse linear algebra | CSR and MSR matrices, sparse direct solves, and sparse matrix operations |
| Iterative solves | Restarted GMRES for user-defined linear operators, with optional ILU preconditioning |
| Factorization updates | QR and Cholesky updates and downdates |
| Build options | CMake or FPM; CMake can fetch missing external dependencies |

## Documentation
The documentation can be found [here](https://jchristopherson.github.io/linalg/).

## Getting Started

Build and install the library with [CMake](#cmake), or build it with
[FPM](#fpm). For FPM projects, add LINALG as a dependency in `fpm.toml` as
shown below. CMake can fetch missing external dependencies; with FPM, install
BLAS, LAPACK, and ARPACK separately.

Once LINALG is available to your project, import its public API with
`use linalg`. For a first solve, see the [standard solution example](#standard-solution-example)
or its [complete source](examples/linalg_lu_example.f90).

## API Overview

The `linalg` module re-exports the library's dense and sparse APIs. Many
operations are provided as procedures (for example, `solve_least_squares_svd`),
while factorizations can also be represented by types that expose factor and
solve methods (for example, `lu_factorization`). This lets you factor a matrix
once and reuse the factorization for multiple right-hand sides. The examples
below show both styles; see the [API documentation](https://jchristopherson.github.io/linalg/)
for argument details and additional routines.

### Procedural and type-bound factorization APIs

For dense LU, both styles can factor a matrix once and solve one or more
right-hand sides. The procedural API returns the factors and pivot array for
you to pass to `solve_lu`:

```fortran
call lu_factor(a, ipvt = ipvt, lu = factors)
x = solve_lu(factors, ipvt, b)
```

The type-bound API keeps the factorization state in an object and exposes
operations as methods:

```fortran
solver = lu_factorization(a)
call solver%factor()
x = solver%solve(b)
```

Choose the procedural form when you want explicit control over the factor
arrays or need to pass them between procedures. Choose the type-bound form
when you prefer the matrix and its factorization state to live together; it
also offers methods such as `update`, `determinant`, and `inverse`. Both forms
support solving multiple right-hand sides.

## Building LINALG
### CMake
This library can be built using [CMake](https://cmake.org/).  For general instructions see [Running CMake](https://cmake.org/runningcmake/).
```txt
cmake -B build -S .
cmake --build build
```
CMake will search for existing installations of BLAS, LAPACK, and ARPACK (via `find_package`).  If any of these are not found on the system, CMake will automatically download and build reference versions of the missing libraries as part of the build, so no additional setup is required to get a working build.

For the optional Intel oneMKL PARDISO solver on 64-bit Windows or Linux,
activate a oneMKL environment and an Intel or GNU Fortran compiler, then
configure with
`-DLINALG_ENABLE_MKL_PARDISO=ON`. Set `MKL_DIR` to the directory containing
`MKLConfig.cmake` if CMake cannot locate it. The option requires oneMKL and
fails configuration if it is unavailable; it never silently selects the
native solver. The build uses oneMKL's LP64 BLAS/LAPACK interface and
PARDISO's separate 64-bit-index interface. ARPACK must use the compatible LP64
ABI. Intel Fortran links to Intel-threaded oneMKL. gfortran links to
GNU-threaded oneMKL on Linux, so that both use one OpenMP runtime. oneMKL has
no GNU-threaded library on Windows, so gfortran links to `mkl_rt` there, which
also needs Intel's OpenMP runtime (`libiomp5md.dll`) on `PATH`. The option is
off by default; FPM builds remain native-only. The optional module lives outside
`src` so FPM does not compile or link it. oneMKL is subject to Intel's license.
Keep oneMKL's complete runtime directory on the library search path (including
`PATH` on Windows), since it loads processor-specific libraries at runtime.

To install the library, run the following from the build directory.
```txt
cmake --install build
```

### FPM
[FPM](https://github.com/fortran-lang/fpm) can also be used to build this library using the provided fpm.toml.
```txt
fpm build
```
**Note:** Unlike the CMake build, FPM does not download or build missing dependencies.  BLAS, LAPACK, and [ARPACK](https://github.com/opencollab/arpack-ng) must already be installed on your system, with their libraries discoverable by the linker (e.g. `libopenblas-dev`, `liblapack-dev`, and `libarpack2-dev` on Debian/Ubuntu, or `mingw-w64-x86_64-openblas` and `mingw-w64-x86_64-arpack` via MSYS2 on Windows), before running `fpm build` or `fpm test`.

The LINALG library can be used within your FPM project by adding the following to your fpm.toml file.
```toml
[dependencies]
linalg = { git = "https://github.com/jchristopherson/linalg" }
```

## Standard Solution Example
This example solves a normally defined system of N equations of N unknowns.

Full example: [examples/linalg_lu_example.f90](examples/linalg_lu_example.f90).

```fortran
type(lu_factorization) :: lu
! a is the coefficient matrix and b is the right-hand side.
lu = lu_factorization(a)
call lu%factor()
x = lu%solve(b)
```

## Overdetermined System Example
This example solves an overdetermined system of M equations of N unknowns.

Full example: [examples/linalg_od_example.f90](examples/linalg_od_example.f90).

```fortran
! a is an overdetermined matrix and b is the right-hand side.
x = solve_least_squares_svd(a, b)
```

## Eigen Analysis Example
This example computes the eigenvalues and eigenvectors of a mechanical system consisting of several masses connected by springs.

Full example: [examples/linalg_eigen_example.f90](examples/linalg_eigen_example.f90).

```fortran
! k and m are the stiffness and mass matrices.
call eigen(k, m, vals, rvecs = modeShapes)
call sort(vals, modeShapes)
natFreq = sqrt(real(vals)) / (2.0d0 * pi)
```

For generalized sparse eigenproblems, `gmres_im` and `gmres_maxits`
configure the inner GMRES solves. Their defaults and meanings match the CSR
solver options described below; `maxiter` instead limits ARPACK iterations.

`eigen_symmetric_checked` is a separate shifted, real symmetric generalized
operator interface that returns a linalg flag, the ARPACK status, and the
status reported by a caller-provided `checked_linear_solver`. The solver must
accurately solve the nonsingular system `(A - sigma*B)x = rhs`; `A` itself is
used for dimension checks, not applied during the iteration. Eigenvalues
nearest the real shift are returned. The caller must supply symmetric
operators and a positive semidefinite `B`; these properties are not checked.
Outputs are unallocated on failure. A singular `B` can require a smaller `ncv`
than the default because the Lanczos basis must fit its effective rank.
Operator callbacks cannot return a status, although nonfinite products are
detected.

## Sparse Matrix Example
The following example solves a sparse system of equations.  In the full example the solution is compared to the solution of the same system of equations but in dense format.

Full example: [examples/linalg_sparse_example.f90](examples/linalg_sparse_example.f90).

```fortran
! sparse is a CSR matrix and b is the right-hand side.
sparse_solver = sparse_lu_factorization(sparse)
call sparse_solver%factor()
x = sparse_solver%solve(b)
```

`sparse_lu_factorization(sparse, im=40, maxits=500)` configures GMRES.
The same options are available on `pgmres_solve` and `pgmres_solver`.
`im` is the restart length, from 1 through the matrix order N, default
`min(N,50)`. Larger values require O(N*im + im**2) workspace. `maxits` is
the positive budget for backend matrix-vector products, default 100: it
includes restart residual products, but not preconditioner applications or
the final wrapper residual check. It is not a count of Krylov steps.

The optional `min_parallel_work` argument tunes ILUT triangular-level
parallelism per solver or preconditioner, for example
`sparse_lu_factorization(sparse, min_parallel_work=524288)` or
`ilu_preconditioner(factors, upper_rows, min_parallel_work=524288)`.
It is also available on `pgmres_solve` and `pgmres_solver`. The default is
262144; zero removes the work threshold but retains the minimum level width
and OpenMP runtime checks. Negative values are invalid. Updating a
`sparse_lu_factorization` resets an omitted setting to the default. Tune only
after measuring the target workload; see the benchmark documentation below.

### Reusable sparse direct solves

#### Native solver

`sparse_direct_solver` provides separate analysis, numerical factorization,
and solve phases. It supports general pivoted sparse LU and sparse Cholesky
for symmetric positive-definite matrices:

```fortran
type(sparse_direct_solver) :: direct
real(real64), allocatable :: solution(:)
integer :: status

call direct%analyze(coefficients, status, ordering="nd", &
    matrix_type="positive_definite")
if (status /= LA_NO_ERROR) error stop "Direct analysis failed"
call direct%factor(coefficients, status)
if (status /= LA_NO_ERROR) error stop "Direct factorization failed"
allocate(solution(size(rhs)))
call direct%solve(rhs, solution, status)
if (status /= LA_NO_ERROR) error stop "Direct solve failed"
```

`matrix_type` is `"general"` by default, or `"positive_definite"` for
Cholesky. SPD input must have a symmetric stored pattern and matching values
within approximately 100 machine epsilons relative to each entry. That test
rejects entries that nearly cancel during assembly, so `symmetry_tolerance`
optionally accepts differences up to that fraction of the largest matrix
entry instead. The factors use one entry of each mirrored pair. Numerical
factorization rejects nonpositive pivots. `ordering` is `"natural"` by
default, `"rcm"` for reverse Cuthill-McKee, `"nd"` for nested dissection
with breadth-first separators, or `"mlnd"` for multilevel nested dissection
(see below). Alternatively, `permutation` supplies a one-based new-to-original
permutation and cannot be combined with `ordering`. The heuristics do not
guarantee less fill. LU accepts a
`pivot_threshold` in `(0,1]`, default 1; it is not applicable to Cholesky.
`refinement_steps` is nonnegative and defaults to one. The solver owns its
data, and `factor_nonzeros()` reports L entries for Cholesky or L plus U
entries for LU, including stored unit L diagonals.

For Cholesky, `get_diagnostics()` returns symbolic factor entries when
`fill_available` is true, including after a checked capacity or allocation
failure. `storage_estimate_available` indicates whether index and value byte
estimates fit in `int64`. The value bytes include the zeros stored to form
dense blocks, which the entry counts exclude. These payloads exclude matrices,
temporary workspace, and allocator overhead. The `failure` string identifies
the most recent checked Cholesky allocation failure;
other failure paths may leave it blank. `parallel_factor` reports whether the
most recent numerical factorization selected the parallel path.

For changed coefficients, call `factor` again with **exactly the same CSR
row pointers and column order**. Cholesky reuses its symbolic factor pattern;
LU reuses the ordering but repeats numerical pivoting and fill discovery.
A failed factorization invalidates numerical factors while retaining the
analysis. A failed analysis clears the previous state. `solve` needs
caller-allocated, nonoverlapping vectors and returns a status; it fills the
output with NaNs on failure. Prepared solves use call-local workspace and
may run concurrently.

The one-shot `sparse_direct_solve` uses the general LU path with natural
ordering, one refinement step, and its existing `droptol` pivot-threshold
argument. Singular matrices retain the legacy NaN result. The separately
named `sparse_lu_factorization` remains the ILUT-GMRES iterative solver.

Cholesky is **supernodal**: columns with similar structure are stored and
factored as dense blocks using level-3 BLAS, so its speed depends on the BLAS
library. An optimized library such as OpenBLAS or oneMKL is strongly
recommended. The parallel factorization runs its own threads and keeps oneMKL
serial within them; the CMake build detects oneMKL automatically. With an FPM
build linked to oneMKL and gfortran, set `MKL_NUM_THREADS=1` instead, because
each factorization can otherwise leave threads and memory behind. LU remains a
scalar algorithm and is much slower on large problems. Fill and peak memory can
be very large for 3D problems with either method. A good ordering matters as
much as the kernel, so measure factor nonzeros and total memory for the
application.

`"mlnd"` spends more time on analysis to find smaller separators than
`"nd"`. For matrices with several unknowns per mesh node, also pass the node
number of each row:

```fortran
call direct%analyze(coefficients, status, ordering="mlnd", &
    matrix_type="positive_definite", nodes=node_of_row)
```

`nodes` holds positive numbers in any order; gaps are allowed, so it still
works after constrained rows are removed. Rows with the same column indices are
grouped automatically, so `nodes` only matters when rows of one node differ,
for example because zero coefficients are not stored. Leave it out if the
unknowns of a node are coupled only to each other and not to the other unknowns
of neighboring nodes, where it can add fill.

These results are for regular finite-element meshes on one four-core machine (gfortran,
oneMKL BLAS, four threads). Times are in seconds, and entries are stored
nonzeros of L:

| Problem | Unknowns | Ordering | L entries | Analysis | Factor |
| --- | ---: | --- | ---: | ---: | ---: |
| 2D scalar, 4-node | 90,601 | `nd` | 5.3 M | 0.09 | 0.04 |
| | | `mlnd` | 4.5 M | 0.19 | 0.04 |
| 2D elasticity, 8-node | 472,642 | `nd` | 130 M | 1.5 | 1.7 |
| | | `mlnd` | 68 M | 1.5 | 0.7 |
| 3D scalar, 8-node | 68,921 | `nd` | 57 M | 0.2 | 1.4 |
| | | `mlnd` | 35 M | 0.7 | 0.7 |
| 3D elasticity, 8-node | 255,552 | `nd` | 687 M | 1.3 | 59.7 |
| | | `mlnd` | 466 M | 5.3 | 26.8 |
| | | `mlnd` with `nodes` | 440 M | 1.6 | 25.1 |

`"mlnd"` pays off from the first factorization in 3D and for larger 2D
elasticity problems. For 2D problems with one unknown per node, its slower
analysis is recovered only after several factorizations with the same pattern,
although it still needs less memory. Finite-difference grids with 5- or
7-point stencils gain little, because `"nd"` already finds good separators
there: fill dropped by only 2-10% in similar tests. The ordering is the same for every run and
number of threads.

Matrix permutation, coefficient preparation, residual work, and Cholesky
factorization use guarded OpenMP, as does the `"mlnd"` ordering. Cholesky
factors independent blocks as OpenMP tasks when the work justifies it. LU
factorization and triangular solves remain serial. OpenMP runtime settings
control the thread limit, and nested teams are avoided. Each task calls BLAS, so limit a separately threaded
BLAS (for example `OPENBLAS_NUM_THREADS=1`) if the threads compete.
The `compact_workspace` argument of `factor` is kept for compatibility and has
no effect, since the supernodal method does not need the array it omitted.
Some internal sparse allocations use the Fortran runtime's default allocation
failure behavior, so extremely large factorizations may terminate rather than
return a recoverable status.

#### Optional oneMKL PARDISO solver

When enabled through CMake, `linalg_pardiso` provides a separate
`pardiso_solver` with analyze, factor, and solve phases:

```fortran
use linalg_pardiso, only : pardiso_solver
use linalg_errors, only : LA_NO_ERROR
type(pardiso_solver) :: direct
integer :: status

call direct%analyze(coefficients, status, matrix_type="positive_definite")
if (status /= LA_NO_ERROR) error stop "PARDISO analysis failed"
call direct%factor(coefficients, status)
if (status /= LA_NO_ERROR) error stop "PARDISO factorization failed"
call direct%solve(rhs, solution, status)
if (status /= LA_NO_ERROR) error stop "PARDISO solve failed"
call direct%release(status)
if (status /= LA_NO_ERROR) error stop "PARDISO release failed"
```

`matrix_type` may be `"general"` (default), `"positive_definite"`, or
`"symmetric_indefinite"` for shifted systems. Symmetric input must include
both triangles and every diagonal, with matching values to approximately 100
machine epsilons of each entry, or to `symmetry_tolerance` times the largest
entry if that option is given. Mirrored entries are averaged. Unsorted rows are accepted and sorted internally. Reuse
`factor` for new values with exactly the original CSR layout. `solve` requires
preallocated, nonoverlapping vectors, returns a status, and fills the output
with NaNs on failure. `backend_status()` returns the latest raw PARDISO code.
The type implements `checked_linear_solver` and can be passed directly to
`eigen_symmetric_checked`.

`analyze` also accepts these optional numerical settings, which apply to every
later factorization. oneMKL's defaults are used for any that are omitted.

| Argument | Matrix types | Effect |
| --- | --- | --- |
| `scaling` | general, symmetric indefinite | Scale rows and columns |
| `matching` | general, symmetric indefinite | Move large entries onto or near the diagonal |
| `pivoting` | symmetric indefinite | `"bunch_kaufman"` (1-by-1 and 2-by-2 pivots) or `"diagonal"` |
| `pivot_perturbation` | general, symmetric indefinite | Replace pivots below about `10**(-pivot_perturbation)` times the matrix norm |
| `symmetry_tolerance` | positive definite, symmetric indefinite | Accepted asymmetry relative to the largest entry |

An option that does not apply to the matrix type returns
`LA_INVALID_INPUT_ERROR`. Try scaling and matching together for difficult
indefinite systems, such as saddle-point or nearly incompressible problems:

```fortran
integer :: positive, negative, perturbed

call direct%analyze(coefficients, status, matrix_type="symmetric_indefinite", &
    scaling=.true., matching=.true., symmetry_tolerance=1.0d-12)
if (status == LA_NO_ERROR) call direct%factor(coefficients, status)
if (status == LA_NO_ERROR) call direct%eigenvalue_counts(positive, negative, &
    status, perturbed)
```

`eigenvalue_counts` returns the numbers of positive and negative eigenvalues
found by the factorization. For `K - shift*M` with positive-definite `M`,
`negative` is the number of eigenvalues below `shift`, which can confirm that
an eigenvalue search missed none. For a tangent stiffness matrix, a nonzero
`negative` indicates an unstable state. Do not rely on the counts if `perturbed`,
the number of replaced pivots, is nonzero.

PARDISO objects are **shared handles**, not independent value copies:
assignment aliases the same state, and release, reanalysis, or finalization
of any alias invalidates all others. Assignment to a live handle releases its
previous state; release handles before assigning enclosing objects, since
Fortran's intrinsic assignment of enclosing objects bypasses defined
component assignment. Check `is_analyzed()` or `is_factored()` before reuse.
Do not release or mutate a handle concurrently with another operation.
PARDISO operations are serialized across handles; PARDISO itself can use
multiple OpenMP threads. Control these using `MKL_NUM_THREADS` and
`OMP_NUM_THREADS`; oneMKL's settings can override the OpenMP defaults.
PARDISO may use pivot perturbation and refinement according to oneMKL's
defaults; always check the application's residual. The library's CSR input
indices still use default integers despite PARDISO's 64-bit interface.

## Matrix-Free Iterative Solves
`gmres_solve` runs a native restarted GMRES with right preconditioning. It accepts
any real `linear_operator` implementing read-only `size(this, dim)` and
`apply(this, x, y)` bindings; it does not require assembled matrix entries or
a transpose.

```fortran
program operator_solution_example
    use iso_fortran_env, only : real64, int32
    use linalg
    use linalg_errors, only : LA_NO_ERROR
    implicit none

    type(csr_matrix) :: coefficients
    type(msr_matrix) :: factors
    type(csr_operator) :: op
    type(ilu_preconditioner) :: preconditioner
    type(iterative_solver_info) :: details
    integer :: upper_rows(3)
    integer :: status
    real(real64) :: rhs(3)
    real(real64), allocatable :: solution(:)

    coefficients = dense_to_csr(reshape([4.0d0, -1.0d0, 0.0d0, &
        -1.0d0, 4.0d0, -1.0d0, 0.0d0, -1.0d0, 4.0d0], [3,3]))
    rhs = [2.0d0, 4.0d0, 10.0d0]
    call lu_factor(coefficients, factors, upper_rows)
    op = csr_operator(coefficients)
    preconditioner = ilu_preconditioner(factors, upper_rows)
    call gmres_solve(op, rhs, solution, preconditioner = preconditioner, &
        tol = 1.0d-10, flag = status, info = details)
    if (status /= LA_NO_ERROR) error stop status
    print '(3F12.6)', solution
end program
```

The solution is `[1, 2, 3]`. The CSR conversion is only for this small example.
A custom matrix-free operator can replace `op`, including when the ILUT factors
come from a separately assembled approximation to the original operator.


| Argument | Contract |
| --- | --- |
| `a` | Required fixed real N-by-N `linear_operator`, N positive. `apply` assigns every output element and does not change the operator. |
| `b` | Required finite N-element `real(real64)` RHS, preserved. |
| `x` | Required allocatable output vector. N-element solution on success, latest backend iterate on iteration/callback failure, unallocated on input/allocation errors. Check `flag` before treating an iterate as a solution. |
| `preconditioner` | Optional fixed N-by-N `linear_operator` applying the right approximate inverse: `z = M**(-1)*r`, not `M*r`. Omit for no preconditioning. Adaptive/variable preconditioning requires a flexible method, not this driver. |
| `tol` | Optional finite relative residual tolerance in `[0,1)`, default `sqrt(epsilon(0.0d0))`. |
| `atol` | Optional finite nonnegative absolute residual tolerance, default zero. `tol` and `atol` cannot both be zero. Success requires `norm2(b-A*x) <= tol*norm2(b)+atol`. |
| `im` | Optional restart length from 1 through `max(2,N)`, default `max(2,min(N,30))`. This backend has no restart limit of 50. Length 1 is GMRES(1). |
| `maxits` | Optional positive budget for backend-requested matrix products, default 300. Includes initial/restart residual products, but not the final wrapper residual check or preconditioner applications. It is not a count of Krylov steps. |
| `x0` | Optional finite N-element initial guess, preserved; omitted means zero. |
| `flag` | Optional library status. `LA_NO_ERROR` requires a verified original-system residual. Invalid inputs, shape errors, workspace overflow/allocation failure, invalid callbacks, or nonconvergence return the documented `LA_*` errors. Omitting `flag` makes errors terminate with `error stop`, even when `info` is supplied. |
| `info` | Optional `iterative_solver_info` output, reset and populated on every return. |

Diagnostics contain `status` (the same library code as `flag`), `backend_status`
(the native termination code, or -1 for a wrapper-enforced budget),
`matvecs` (all actual A applications, including final verification),
`preconditioner_applications`, `residual_norm`, `target_residual`, and `converged`.
The residual is independently checked even after an Arnoldi breakdown, which
can indicate an exact solution. A raw nonzero backend code therefore does not
alone imply failure; use `status` and `converged`. When no residual can be
evaluated safely, `residual_norm` is initialized to `huge(0.0d0)`.

`csr_operator(a)` validates and owns a deep copy of a nonempty finite CSR matrix;
its `size` and `apply` bindings provide matrix products. Rectangular operators
can be constructed, but GMRES rejects them. `ilu_preconditioner(lu, ju)` validates
and owns copies of prepared MSR factors and upper-row pointers. Its `apply`
binding performs the MSR triangular solves only, not an inner iterative solve. Both adapters require
correctly sized, nonoverlapping input/output vectors; invalid construction or
direct binding calls use `error stop`. Default-constructed adapters have size
zero until initialized. Changing or releasing source arrays after construction
does not change the adapters.

### Algebraic multigrid preconditioning

`amg_setup` prepares a fixed smoothed-aggregation V-cycle from an assembled
scalar SPD CSR matrix. For example, with `coefficients` and `rhs` already set:

```fortran
type(csr_operator) :: op
type(amg_preconditioner) :: amg
type(iterative_solver_info) :: info
integer :: status
real(real64), allocatable :: solution(:)

op = csr_operator(coefficients)
call amg_setup(coefficients, amg, status)
if (status /= LA_NO_ERROR) error stop "AMG setup failed"
call gmres_solve(op, rhs, solution, preconditioner=amg, &
    tol=1.0d-8, flag=status, info=info)
if (status /= LA_NO_ERROR) error stop "GMRES failed"
```

`amg_setup` targets scalar diffusion-like problems. Symmetry and positive
definiteness are required but not fully checked; positive diagonals and a
successful coarse Cholesky factorization do not prove them. Neither AMG setup
supports singular systems, adaptive cycles, or GPU execution. Setup returns
a nonzero status on invalid
storage, failure to coarsen, a nonpositive diagonal or coarse Cholesky failure,
or a checked allocation or default-integer CSR index-capacity limit. Sparse
products count their structural output entries exactly before allocation;
explicit zeros still occupy CSR storage. The hierarchy owns its data; rebuild
it when coefficients change unless the application validates
that reuse remains effective. `level_count()` and `operator_nonzeros()`
report the number of levels and the sum of stored level-matrix entries
(excluding interpolation matrices and workspace). `storage_bytes()` estimates
the persistent hierarchy array payload, including interpolation, but excludes
allocation metadata, setup temporaries, and per-application workspace.
Setup releases intermediate coarse products after each level and forms
elasticity interpolation in place. Peak setup memory can nevertheless be
substantially larger than the persistent hierarchy.

Both AMG setup routines accept an optional `restriction` strategy:

* `AMG_RESTRICTION_TRANSPOSE` (default) stores the full CSR transpose of
  interpolation.
* `AMG_RESTRICTION_INDEXED` stores transpose row and column indices plus
  positions referring to the interpolation values, avoiding duplicated values.
* `AMG_RESTRICTION_SCATTER` stores no transpose and applies restriction from
  interpolation. Parallel applications allocate one coarse vector per thread;
  calls inside an OpenMP region use serial restriction to avoid nested teams.

The latter two are experimental alternatives. Both use a temporary indexed
transpose to construct Galerkin coarse operators; scatter discards it after
each level. Parallel scatter changes floating-point summation order. An invalid
strategy returns `LA_INVALID_INPUT_ERROR` during setup. Workspace allocation
failure during `apply` terminates with `error stop`. As with other setup
temporaries and apply workspaces, scatter's per-thread vectors are not included
in `storage_bytes()`.

The `csr_matmul_checked` and `csr_transpose_checked` subroutines in
`linalg_sparse` write into an owned output and return `LA_NO_ERROR` or an
allocation/index-capacity error; multiplication also checks dimensions. Their
input CSR storage must already be valid, and outputs are uninitialized on
failure. Outputs must not alias the inputs. The ordinary `matmul` and
`transpose` forms terminate on a checked
allocation or index-capacity failure.
`csr_indexed_matmul_checked` provides the same checked allocation behavior
for a left CSR operand whose entries refer to a separate value array. Its
caller must provide valid, dimensionally compatible CSR arrays and indices.

AMG sparse products choose at most one thread per 50,000 stored entries, up
to the OpenMP runtime limits, and do not create nested teams when called inside
an active parallel region. Setup and coarse solves are not fully parallelized.
If linked BLAS also uses threads, configure its thread count to avoid
oversubscription. Concurrent calls from non-OpenMP threads can also create
independent teams, so applications should set suitable runtime limits.
The [AMG benchmark](benchmarks/gmres/README.md#3d-finite-element-amg-benchmark)
compares AMG and ILUT on a 3D diffusion problem.

#### Elasticity-aware AMG

`elasticity_amg_setup` is an alternative setup for the same reusable
`amg_preconditioner` type. It aggregates connected nodes, constructs a local
basis from rigid-body or caller-supplied near-nullspace modes, smooths that
basis, and builds Galerkin coarse operators. For an SPD elasticity matrix:

```fortran
type(amg_preconditioner) :: amg
type(csr_operator) :: op
integer :: status
real(real64), allocatable :: solution(:)

! node_of_row and component_of_row have one entry per matrix equation.
! coordinates has shape (2, number_of_nodes) or (3, number_of_nodes).
op = csr_operator(coefficients)
call elasticity_amg_setup(coefficients, amg, status, node_of_row, &
    coordinates=coordinates, components=component_of_row)
if (status /= LA_NO_ERROR) error stop "Elasticity AMG setup failed"
call gmres_solve(op, rhs, solution, preconditioner=amg, &
    tol=1.0d-8, flag=status)
if (status /= LA_NO_ERROR) error stop "GMRES failed"
```

`node_of_row` contains positive coordinate-column indices in matrix row order;
they need not be consecutive. `component_of_row` contains 1 through the
coordinate dimension and may not repeat within a node. Rows can be in any
order, and nodes can have only some components after constraint elimination.
Coordinates must be finite and are in a consistent Cartesian coordinate system;
the setup constructs two translations and one rotation in 2D, or three of
each in 3D. Isolated diagonal equations, including symmetric identity
constraint rows, are left to the smoother rather than included in the coarse
space. Other constraint representations are not detected; provide suitable
explicit candidates when necessary.

Alternatively, omit `coordinates` and `components`, and supply
`candidates=near_nullspace`, an `N`-by-`m` finite array with `1 <= m <= N`
and at least one nonzero entry. This form also accommodates nonstandard unknown ordering,
partial nodes, and application-specific modes. Each row still needs its node
index. Zero and locally dependent candidate columns are permitted, and local
bases are rank-reduced. Exactly one input form must be supplied.

The matrix, including any shift used for modal analysis, must be SPD. A
free-body stiffness matrix is singular and is not supported directly.
Positive diagonals and a successful coarse Cholesky factorization do not
establish SPD; callers must enforce the requirement. In particular, an
interior spectral shift can produce an indefinite matrix, for which this
preconditioner is not appropriate. The setup reports invalid input, dimension
errors, coarsening failure, and numerical or capacity errors through `status`;
the output is uninitialized on failure.

This is a fixed approximate inverse for `gmres_solve`, not a complete linear
solver or a direct replacement for the solver required by shift-invert ARPACK.
To use it there, a prepared solver must run a sufficiently accurate inner
iterative solve and propagate failures. Setup and hierarchy storage can be
substantial; nodal aggregation is heuristic and depends on row ordering.
Measure setup time, memory, and convergence for the target mesh and material.

Callbacks must remain fixed linear maps and must handle their own failures:
`linear_operator%apply` has no status argument. The wrapper rejects nonfinite
callback inputs and outputs, checks workspace slices for bounds and overlap,
and checks 32-bit backend workspace arithmetic before allocating. Krylov memory
scales as `O(N*im + im**2)`.

**Concurrency:** the GMRES backend keeps all Krylov state in local allocations.
Solves may run concurrently when each call uses its own output arguments and
the operator callbacks are safe to call concurrently.

**OpenMP:** the CMake build requires OpenMP. The CSR matrix-vector product, the
level-scheduled ILU/LU triangular solves, and the GMRES dot products and norms
use size-based parallelism. Control the thread count with `OMP_NUM_THREADS`.
Triangular levels also use an empirical work estimate to avoid small parallel
regions; runtime settings such as `OMP_THREAD_LIMIT` and
`OMP_MAX_ACTIVE_LEVELS` can limit teams and nesting.
See [the sparse GMRES benchmark](benchmarks/gmres/README.md)
for reproducible large-system measurements.

## External Libraries
Here is a list of external code libraries utilized by this library.
- [BLAS](http://www.netlib.org/blas/)
- [LAPACK](http://www.netlib.org/lapack/)
- [ARPACK](https://github.com/opencollab/arpack-ng)
- [QRUpdate](https://sourceforge.net/projects/qrupdate/)

When building with CMake, these dependencies do not necessarily have to be pre-installed.  The build will initially look for installed items, but if not found, will then download and build the latest version as part of the build process.  When building with FPM, however, BLAS, LAPACK, and ARPACK must already be installed on the system as FPM does not build missing dependencies (see [Building LINALG](#building-linalg)).

## License

This project is licensed under the **MIT License**.

See the [LICENSE](LICENSE) file for details.
