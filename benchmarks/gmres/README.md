# Sparse GMRES benchmark

## 3D elasticity benchmark

`linalg_elasticity_benchmark` compares the library's sparse Cholesky solver,
elasticity-aware AMG with GMRES, and ILUT with GMRES. It assembles the reduced
stiffness matrix of an isotropic, fully clamped cube using unit-sized Q1
hexahedral elements and 2-by-2-by-2 Gauss integration. Young's modulus is 1
and Poisson's ratio is 0.3. All three displacement components are eliminated
on the exterior faces. An interior grid of width `g` has `3*g**3` free DOFs:
`g=44` gives 255,552, `g=56` gives 526,848, and `g=69` gives 985,527.

The right-hand side is `A*x_exact`, with a smooth, nonzero manufactured
displacement field. Each successful solve is independently checked against
the true relative residual `1e-8`, and reports its relative solution error.
The benchmark checks the element matrix's symmetry, rigid translations, and
uniform-strain energy. Roundoff-sized stencil coefficients are set to zero.

Build the release benchmark with `BUILD_LINALG_BENCHMARKS=ON`, then select one
method per process:

```powershell
cmake --preset gfortran-release-static -DBUILD_LINALG_BENCHMARKS=ON
cmake --build build\gfortran-release-static --target linalg_elasticity_benchmark
$env:OMP_NUM_THREADS = '4'
.\build\gfortran-release-static\benchmarks\gmres\linalg_elasticity_benchmark.exe 56 amg
```

The executable accepts `amg`, `amg-indexed`, `amg-scatter`, `ilut`,
`chol`, `chol-geo`, `chol-compact`, `chol-geo-compact`, `chol-mlnd`, or
`chol-mlnd-nodes`. With `LINALG_ENABLE_MKL_PARDISO=ON`, it also accepts `pardiso` for oneMKL's
positive-definite direct solver. The AMG methods
respectively select a stored transpose, an indexed
transpose, or scatter restriction. All use rigid-body candidates constructed
from the node coordinates. ILUT uses a `1e-3` drop tolerance.
Both iterative methods use restarted GMRES with restart 30, a 300-product
budget, and relative tolerance `1e-8`. Cholesky uses nested dissection and the
library's default one refinement step. `chol-geo` uses a benchmark-specific
geometric nested-dissection permutation: it groups the three displacement DOFs
at each node and recursively splits the longest coordinate axis with a
one-node separator plane. This exploits the regular mesh and is not a general
unstructured-mesh ordering. `chol-mlnd` uses the general multilevel
nested-dissection ordering, and `chol-mlnd-nodes` also passes it the node of
each unknown. The `-compact` variants request the reduced
parallel factor workspace. The benchmark reports whether that path was
actually selected. Setup timings include ILUT factor
construction and preconditioner copying or AMG hierarchy construction;
Cholesky reports symbolic analysis separately. The time to construct GMRES's
owned CSR operator is reported separately. Matrix assembly and right-hand
side construction are timed separately and excluded from solver timings.

On Windows, the companion runner isolates each configuration and records
per-case output plus a CSV containing elapsed time, exit status, and sampled
working-set memory. A Windows job object enforces a process committed-memory
limit before execution and records peak committed memory. For example:

```powershell
.\benchmarks\gmres\run_elasticity_benchmark.ps1 `
    -Executable (Resolve-Path .\build\gfortran-release-static\benchmarks\gmres\linalg_elasticity_benchmark.exe) `
    -OutputDirectory C:\benchmark-results\elasticity
```

The default sweep tests grids 44, 56, and 69, the three solver methods, and
1, 2, 4, and 8 OpenMP threads. It uses a 600-second per-process time limit,
a 4096 MiB committed-memory limit, and a 1536 MiB available-physical-memory
reserve. The limits include assembly and can be changed through `MaxSeconds`,
`MaxPrivateMiB`, and `MinFreeMiB`. A case stopped by a limit is reported as
such, not as a successful solve. The job object may cause an allocation to fail
before the process reaches the cap. The time and available-memory safeguards
are sampled and may miss brief excursions. Run on a machine with sufficient
headroom, and choose lower limits when sharing it. Output files are not
overwritten. Set the runtime library path before running; the runner disables
dynamic teams and limits OpenBLAS/MKL to one thread for the native and
iterative methods. For `pardiso`, it sets `MKL_NUM_THREADS` to the requested
thread count and disables MKL dynamic threading. The reported OpenMP team
size is not an independent measurement of PARDISO's internal thread usage.
To compare the three restriction strategies, pass
`-Methods amg,amg-indexed,amg-scatter` to the runner.
Use `-MaxPrivateMiB 6144` to raise the process limit to 6 GiB when the machine
has sufficient headroom.

The direct factorization and AMG hierarchy can require substantially more
memory than the input matrix. Their scalability, the relative method timings,
and any benefit from additional threads must be measured for each workload.

### Supernodal Cholesky

These single runs on the Windows i7-4790K machine described below compare the
native Cholesky factorization before and after it became supernodal. Both used
GNU Fortran 15.2, `-O3`, `mkl_rt` with `MKL_NUM_THREADS=1`, and four OpenMP
threads, with no memory cap. Fill is unchanged.

| DOFs | Ordering | L entries | Scalar factor (s) | Supernodal factor (s) |
|---:|---|---:|---:|---:|
| 24,000 | Graph ND | 22,494,863 | 24.4 | 0.53 |
| 24,000 | Geometric ND | 11,363,217 | 5.6 | 0.19 |
| 65,856 | Graph ND | 101,826,949 | 206 | 4.1 |
| 65,856 | Geometric ND | 48,047,379 | 43 | 1.0 |
| 255,552 | Geometric ND | 327,152,139 | Over 600 | 13.6 |

The scalar 255,552-DOF result is the capped run reported under
[Cholesky ordering and workspace investigation](#cholesky-ordering-and-workspace-investigation).
All supernodal runs passed the residual check. Later sections that describe
Cholesky results were measured with the scalar algorithm; their fill counts
still apply, but their factor times, workspace, and pointer-capacity limits do
not.

### oneMKL PARDISO comparison

These are single runs on the same shared Windows machine described below,
using Intel Fortran 2026.2.1, oneMKL 2026.2, and a release build. Each run
had the 6144 MiB process commit cap, 600-second limit, and 1536 MiB physical
memory reserve. Unlike the native and iterative runs below, this build used
Intel Fortran and oneMKL rather than GNU Fortran and the local BLAS; timings
are therefore not a controlled compiler or library comparison.
Analysis time includes CSR validation, sorting, and conversion for PARDISO.

| DOFs | Requested threads | Analysis (s) | Factor (s) | Solve (s) | Peak commit (MiB) |
|---:|---:|---:|---:|---:|---:|
| 255,552 | 1 | 5.483 | 38.649 | 0.868 | 3,709.3 |
| 255,552 | 2 | 3.851 | 24.856 | 0.730 | 3,760.1 |
| 255,552 | 4 | 2.807 | 18.073 | 0.661 | 3,867.4 |
| 255,552 | 8 | 3.164 | 21.143 | 0.968 | 4,026.1 |

All four 255,552-DOF solves passed the residual check; their true relative
residuals were approximately `4.6e-14`. At 526,848 DOFs, analysis completed
but PARDISO returned `-2` (insufficient memory) in factorization for every
thread count. At 985,527 DOFs it returned `-2` during analysis for every
thread count. The job limit can reject an allocation before the measured
peak reaches 6144 MiB. These failures do not establish the uncapped memory
requirement.

### Original example results

The following are single runs on Windows with an Intel i7-4790K (four physical
cores, eight logical threads), 16 GiB RAM, GNU Fortran 15.2.0 with `-O3`, and
the local BLAS/LAPACK libraries. OpenMP dynamic teams were
disabled and processor binding was requested. Each process had a 4096 MiB
Windows job committed-memory limit and a 600-second time limit. Other activity
on the shared machine was not controlled.

| DOFs | Threads | ILUT setup (s) | GMRES solve (s) | Peak commit (MiB) |
|---:|---:|---:|---:|---:|
| 526,848 | 1 | 21.289 | 10.025 | 2,173.6 |
| 526,848 | 2 | 21.165 | 9.657 | 2,173.5 |
| 526,848 | 4 | 21.173 | 9.712 | 2,173.7 |
| 526,848 | 8 | 21.136 | 9.677 | 2,173.8 |
| 985,527 | 1 | 40.199 | 25.497 | 4,087.8 |
| 985,527 | 2 | 40.890 | 25.552 | 4,087.8 |
| 985,527 | 4 | 40.552 | 24.594 | 4,087.9 |
| 985,527 | 8 | 40.529 | 24.598 | 4,088.3 |

These original runs used the stored-transpose AMG implementation, before the
restriction prototypes below. The ILUT solves took 49 and 62 matrix
applications, respectively; their true relative residuals were `7.27e-9`
and `7.76e-9`. The larger case was
within 9 MiB of the process limit. Neither the elasticity AMG nor the direct
solver completed setup at either size or any thread count: AMG returned status
105 during hierarchy construction; Cholesky returned status 105 during
symbolic analysis under the cap. Status 105 includes allocation and
index-capacity failures, so it does not by itself identify the cause. The
AMG job peaks were about 2,135 and 2,476 MiB, respectively; a peak below the
cap does not rule out a rejected larger allocation. A subsequent one-thread
trace identified conservative sparse-product index-capacity checks as the
AMG failure sites in these original runs. No end-to-end speed comparison with
those methods is possible from these runs.

An earlier preliminary Cholesky trial used sampling alone and briefly reached
about 8,846 MiB committed before it was stopped. It is excluded from the table;
the reported sweep used the operating-system-enforced limit.

### AMG setup memory comparison

The following single-thread runs compare the original hierarchy setup with
checked exact sparse-product counts and shorter-lived setup intermediates.
They use the same machine, compiler, workload, and process limits described
above. Peak commit includes the whole process, not just AMG setup. Other
activity on the shared machine was not controlled.

| DOFs | Original peak (MiB) | Updated peak (MiB) | Original setup (s) | Updated setup (s) |
|---:|---:|---:|---:|---:|
| 24,000 | 169.7 | 137.6 | 1.861 | 1.727 |
| 98,304 | 798.3 | 679.1 | 12.642 | 11.911 |

Both versions converged in 21 and 25 matrix applications, respectively,
with true relative residuals `9.19e-9` and `6.83e-9`. These are single-run
observations, not general performance guarantees.

At 526,848 and 985,527 DOFs the updated setup progressed beyond the previous
conservative checks but still returned status 105 under the 4096 MiB process
limit, with peak commits of 4,052.9 and 3,986.1 MiB. Status 105 does not
distinguish a failed allocation from an actual CSR index-capacity limit; the
peak alone does not establish which occurred. Neither case reached a solve.

### Restriction strategy prototypes

The following single runs compare the default stored transpose with the
experimental indexed and scatter restrictions on the same machine and with
the same process limits as above. The problem has 98,304 DOFs. Peak commit
is for the whole process; setup and solve times exclude matrix assembly.
Other activity on the shared machine was not controlled.

| Restriction | Threads | Setup (s) | Solve (s) | Peak commit (MiB) |
|---|---:|---:|---:|---:|
| Transpose | 1 | 12.210 | 1.587 | 679.0 |
| Transpose | 2 | 12.987 | 1.213 | 679.0 |
| Transpose | 4 | 12.236 | 1.105 | 679.0 |
| Transpose | 8 | 12.410 | 1.112 | 679.4 |
| Indexed | 1 | 12.879 | 2.083 | 647.3 |
| Indexed | 2 | 12.548 | 1.408 | 647.4 |
| Indexed | 4 | 13.230 | 1.323 | 647.6 |
| Indexed | 8 | 13.409 | 1.222 | 647.5 |
| Scatter | 1 | 12.968 | 1.622 | 614.4 |
| Scatter | 2 | 12.468 | 1.231 | 614.5 |
| Scatter | 4 | 12.491 | 1.126 | 614.6 |
| Scatter | 8 | 13.043 | 1.109 | 615.4 |

Persistent hierarchy array payloads were 483.4, 448.6, and 378.9 MiB,
respectively, excluding temporary and per-application workspace. All runs
used 25 matrix applications and had a true relative residual of `6.83e-9`.
These single observations are not general performance guarantees.

For 526,848 DOFs, the same comparison produced:

| Restriction | Threads | Setup (s) | Solve (s) | Peak commit (MiB) | Result |
|---|---:|---:|---:|---:|---|
| Transpose | 1 | - | - | 4,052.8 | Setup status 105 |
| Transpose | 2 | - | - | 4,052.8 | Setup status 105 |
| Transpose | 4 | - | - | 4,052.9 | Setup status 105 |
| Transpose | 8 | - | - | 4,053.1 | Setup status 105 |
| Indexed | 1 | 122.093 | 17.405 | 4,004.1 | Success |
| Indexed | 2 | 121.311 | 11.780 | 4,004.2 | Success |
| Indexed | 4 | 120.085 | 10.506 | 4,004.3 | Success |
| Indexed | 8 | 120.044 | 9.946 | 4,004.5 | Success |
| Scatter | 1 | 119.957 | 12.653 | 3,820.9 | Success |
| Scatter | 2 | 120.091 | 8.867 | 3,820.9 | Success |
| Scatter | 4 | 119.705 | 8.688 | 3,821.0 | Success |
| Scatter | 8 | 119.143 | 8.580 | 3,821.1 | Success |

The indexed and scatter hierarchies contained 2,823.1 and 2,393.7 MiB of
persistent arrays, respectively. All successful runs used 31 matrix
applications and had a true relative residual of `9.22e-9`. The failed
transpose runs did not reach the same setup phase as the successful runs, so
their peaks are not a direct measure of memory savings.

At 985,527 DOFs, all three strategies returned status 105 during setup at
every thread count. Status 105 includes allocation failures and CSR
index-capacity exhaustion; these runs did not establish the precise cause.
A peak below the 4096 MiB process limit does not rule out a rejected larger
allocation. These are single runs on a shared machine, not performance
guarantees.

### Six-GiB elasticity sweep

The following single runs use the same machine and workload described above,
with a 6144 MiB process commit limit, a 600-second per-case time limit, and
a 1536 MiB sampled free-memory reserve. Setup and peak are for one thread;
solve times are shown for each requested thread count. Setup and solve times
exclude matrix assembly and GMRES operator construction. Peak commit covers
the entire process, including setup and solve.

| DOFs | Method | Setup 1t (s) | Peak 1t (MiB) | Solve 1t (s) | Solve 2t (s) | Solve 4t (s) | Solve 8t (s) |
|---:|---|---:|---:|---:|---:|---:|---:|
| 255,552 | AMG transpose | 45.967 | 1,928.1 | 5.168 | 3.695 | 3.494 | 3.118 |
| 255,552 | AMG indexed | 45.237 | 1,841.5 | 6.677 | 4.769 | 4.298 | 4.000 |
| 255,552 | AMG scatter | 47.392 | 1,754.3 | 5.439 | 3.823 | 3.562 | 3.497 |
| 255,552 | ILUT | 10.059 | 1,046.3 | 3.802 | 3.680 | 3.722 | 3.603 |
| 255,552 | Cholesky | - | 3,262.0 | - | - | - | - |
| 526,848 | AMG transpose | 116.986 | 4,188.3 | 12.737 | 9.163 | 7.990 | 8.464 |
| 526,848 | AMG indexed | 118.824 | 4,004.1 | 17.109 | 11.838 | 10.528 | 9.922 |
| 526,848 | AMG scatter | 119.255 | 3,821.0 | 12.565 | 8.815 | 9.346 | 8.586 |
| 526,848 | ILUT | 21.322 | 2,173.5 | 10.111 | 9.765 | 9.846 | 9.661 |
| 526,848 | Cholesky | - | 1,322.2 | - | - | - | - |
| 985,527 | AMG transpose | - | 5,978.9 | - | - | - | - |
| 985,527 | AMG indexed | - | 6,058.8 | - | - | - | - |
| 985,527 | AMG scatter | - | 5,803.9 | - | - | - | - |
| 985,527 | ILUT | 40.325 | 4,087.9 | 25.654 | 24.589 | 24.553 | 24.324 |
| 985,527 | Cholesky | - | 2,491.4 | - | - | - | - |

Cholesky returned status 105 during factorization at 255,552 DOFs and during
symbolic analysis at both larger sizes, at every thread count. At 985,527
DOFs, each AMG strategy returned status 105 during setup at every thread
count. These failures did not reach a solve; failed-run peaks are not
directly comparable with successful-run peaks. Status 105 includes allocation
and index-capacity failures and does not by itself identify the cause. The
job limit can reject an allocation even when the reported peak is below the
cap.

The successful AMG runs used 28 and 31 matrix applications at the two smaller
sizes, respectively; ILUT used 40, 49, and 62 at the three sizes. All
successful solves passed the `1e-8` true relative residual check. No runs were
stopped by the time or sampled memory-reserve safeguards. These single runs on
a shared machine are not general performance guarantees.

### Cholesky ordering and workspace investigation

The following single runs use the Windows machine, compiler, thread controls,
and 6144 MiB process cap described above. Analysis counts the exact symbolic
lower-factor entries before allocation. The payload estimate below contains
only factor row indices, column pointers, and values; it excludes matrix
copies, numerical workspace, and runtime overhead.

| DOFs | Ordering | Predicted L entries | Factor payload (GiB) | Result, 1 thread |
|---:|---|---:|---:|---|
| 255,552 | Graph ND | 687,313,384 | 7.68 | Factor value allocation failed |
| 255,552 | Geometric ND | 327,152,139 | 3.66 | Factorization exceeded 600 s |
| 526,848 | Graph ND | 1,968,395,671 | 22.00 | Factor row-index allocation failed |
| 526,848 | Geometric ND | 894,194,579 | 10.00 | Factor value allocation failed |
| 985,527 | Graph ND | 4,733,774,745 | 52.91 | Factor pointer capacity exceeded |
| 985,527 | Geometric ND | 2,137,795,314 | 23.90 | Factor row-index allocation failed |

The 255,552-DOF geometric run reached a 4,392.1 MiB process peak before
the time limit; it did not finish, so neither its full memory requirement nor
its residual is known. Allocation failures were observed under the 6 GiB job
limit and do not alone prove that the job limit, rather than another system
commit limit, caused them.

The ordering benefit was also measured on smaller meshes, with four requested
threads. Both runs completed and verified the true relative residual.

| DOFs | Ordering | Factor entries | Analysis (s) | Factor (s) | Peak commit (MiB) |
|---:|---|---:|---:|---:|---:|
| 24,000 | Graph ND | 22,494,863 | 0.368 | 23.656 | 315.7 |
| 24,000 | Geometric ND | 11,363,217 | 0.145 | 5.789 | 188.1 |
| 65,856 | Graph ND | 101,826,949 | 1.650 | 206.291 | 1,328.9 |
| 65,856 | Geometric ND | 48,047,379 | 0.648 | 43.304 | 712.3 |

For the 24,000-DOF mesh, both orderings selected the serial numerical path
despite requesting four threads; compact workspace consequently did not
change its allocation. To exercise the parallel path separately, a synthetic
block-diagonal SPD problem with 512 dense 128-by-128 blocks and 4,227,072
factor entries was measured at four threads. Standard versus compact
workspace used 504.9 versus 489.0 MiB peak process commit and 0.458 versus
0.573 seconds for factorization; both had a `3.98e-16` true relative residual.
This independent-block workload is not representative of a connected
elasticity mesh, and the difference in single-run times is not a general
performance guarantee.

## 3D finite-element AMG benchmark

`linalg_amg_benchmark` assembles the interior of a uniform-grid trilinear
hexahedral finite-element diffusion operator with homogeneous Dirichlet
boundaries. It compares fixed smoothed-aggregation AMG and ILUT with the same
right-preconditioned GMRES tolerance, manufactured solution, and initial
guess. It prints setup and solve times, matvec and preconditioner counts,
verified true residual, solution error, hierarchy/factor nonzeros, and
estimated persistent array payload.

```powershell
$env:OMP_NUM_THREADS = "4"
$env:OMP_MAX_ACTIVE_LEVELS = "1"
$env:OPENBLAS_NUM_THREADS = "1"
.\build\gfortran-release-static\benchmarks\gmres\linalg_amg_benchmark.exe 32 both
.\build\gfortran-release-static\benchmarks\gmres\linalg_amg_benchmark.exe 81 both
```

The arguments are the number of interior grid points per axis (default 32)
and `amg`, `ilut`, or `both` (default `both`). Grid 81 has 531,441 unknowns.
The benchmark checks convergence but does not measure peak memory. The reported
AMG storage includes interpolation; ILUT storage includes the factor arrays
and upper-row pointers. Both exclude allocation metadata, setup temporaries,
and per-solve workspace. The ILUT adapter also owns a copy of the factors and
schedule data, which are excluded from its reported factor-array storage.
Use repeated,
controlled runs and representative application matrices before drawing
performance conclusions. Setup currently uses serial sparse products and
greedy aggregation. Runtime, memory, and convergence can change substantially
with coefficients, matrix ordering, and hardware.

On one Windows/gfortran 16.1 Release run with four OpenMP threads,
`OMP_DYNAMIC=FALSE`, `OMP_MAX_ACTIVE_LEVELS=1`, and one OpenBLAS thread,
grid 81 produced the following illustrative results:

| Method | Setup (s) | Solve (s) | Matvecs / applies | True relative residual |
| --- | ---: | ---: | ---: | ---: |
| AMG | 13.07 | 1.04 | 13 / 11 | `6.42e-9` |
| ILUT | 21.01 | 3.64 | 36 / 33 | `8.60e-9` |

AMG reported 940,931,260 persistent hierarchy-array bytes and ILUT reported
275,048,448 factor-array bytes. These figures have the exclusions described
above and are not peak-memory measurements. AMG was released before the ILUT
measurement. This single synthetic run is not a scaling or speedup guarantee.

### Sparse direct comparison

The same executable also accepts `chol` or `lu`, followed by `natural`,
`rcm` (default), `nd`, or `mlnd`, for the reusable sparse direct solver:

```powershell
.\build\gfortran-release-static\benchmarks\gmres\linalg_amg_benchmark.exe 20 chol rcm
.\build\gfortran-release-static\benchmarks\gmres\linalg_amg_benchmark.exe 20 chol nd
.\build\gfortran-release-static\benchmarks\gmres\linalg_amg_benchmark.exe 20 lu rcm
```

It reports analysis, factorization, and solve-with-refinement times, factor
nonzeros, true residual, and solution error. Cholesky counts only L; LU counts
L and U including the unit L diagonal. Analysis builds the Cholesky symbolic
pattern, while LU discovers numerical fill during factorization. Both
algorithms can consume far more memory than the input matrix on 3D grids:
start small and inspect factor fill before increasing the grid. In particular,
do not assume that the 81-grid iterative benchmark fits for direct solves.
The benchmark does not measure peak memory.
For example, one 20-grid run (8,000 equations, 149,512 input entries) with
RCM produced 4,842,560 Cholesky L entries and 9,685,120 LU entries. This
illustrates fill for this particular matrix, not a general memory estimate.
Cholesky factors groups of dense column blocks as OpenMP tasks and falls back
to serial factorization when there is too little work. LU remains serial. The
`nd` ordering uses breadth-first graph separators, which need not be optimal for
fill or concurrency. `mlnd` spends more analysis time to find smaller ones.

On one shared Windows machine with gfortran 16.1 Release, one OpenBLAS thread,
`OMP_DYNAMIC=FALSE`, `OMP_THREAD_LIMIT=4`, and `OMP_MAX_ACTIVE_LEVELS=1`,
the 20-grid example gave the following with the scalar Cholesky algorithm used
before version 4.2:

| Ordering | OpenMP threads | Factor (s) | Factor nnz | True relative residual |
| --- | ---: | ---: | ---: | ---: |
| RCM | 1 | 1.66 | 4,842,560 | `5.61e-16` |
| ND | 1 | 0.93-0.96 | 2,516,859 | `5.66e-16` |
| ND | 2 | 0.91-1.00 | 2,516,859 | `5.66e-16` |
| ND | 4 | 0.98-1.04 | 2,516,859 | `5.66e-16` |

These are one RCM run and two ND runs; they demonstrate reduced fill from
ordering, not multithread scaling. The ND numerical factorization chose the
serial fallback because too little work was in wide levels. Separate
50-millisecond process-memory samples for one-thread runs saw peak working
sets of approximately 76 MB for RCM and 48 MB for ND. These are whole-process
working-set observations, may miss a late peak, and are not factor-storage
estimates.

For comparison, a separate synthetic matrix of 256 independent dense
100-by-100 SPD blocks (`2I + ones`) produced three factorization times of
0.135-0.151 s with one thread and 0.099-0.107 s with four threads. This
favorable wide-level example is not representative of a connected 3D
problem. All results depend on the machine and other workloads.

## Existing sparse GMRES benchmark

Build an optimized version with `BUILD_LINALG_BENCHMARKS=ON`, for example:

```powershell
cmake --preset gfortran-release-static -DBUILD_LINALG_BENCHMARKS=ON
cmake --build build\gfortran-release-static
```

Run `linalg_gmres_benchmark` with positional arguments:

```powershell
$env:OMP_NUM_THREADS = "1"
.\build\gfortran-release-static\benchmarks\gmres\linalg_gmres_benchmark.exe 80 diffusion 3 200
.\build\gfortran-release-static\benchmarks\gmres\linalg_gmres_benchmark.exe 160 convection 3 200
.\build\gfortran-release-static\benchmarks\gmres\linalg_gmres_benchmark.exe 160 convection 100 200 1e-2 1e-6
.\build\gfortran-release-static\benchmarks\gmres\linalg_gmres_benchmark.exe 256 chains 20 100
.\build\gfortran-release-static\benchmarks\gmres\linalg_gmres_benchmark.exe 256 chains 20 100 1.4901161193847656e-8 1e-8 524288
```

Arguments are grid edge length (default 80), problem (`diffusion`,
`convection`, or `chains`; default `diffusion`), GMRES repetitions (default 3), and ILUT
application repetitions (default 200), ILUT drop tolerance (default
`sqrt(epsilon)`), GMRES relative tolerance (default `1e-8`), and minimum
parallel work (default 262144). All systems have
`grid**2` unknowns. The symmetric shifted diffusion and nonsymmetric
convection-diffusion-like problems use five-point stencils; `chains` consists
of `grid` independent tridiagonal blocks of length `grid`, designed to produce
wide triangular dependency levels. All use a known, nonconstant solution.
Grid sizes 80 and 160 give 6,400 and 25,600 unknowns. Larger grids can be used
subject to memory and runtime limits.

The program reports ILUT factorization plus adapter/schedule setup separately
from mean application time, repeated preconditioner construction, and GMRES
solve times. It also separately measures CSR/factor validation, matrix and factor
copies, and schedule construction. It compares the reusable operator/preconditioner API with the CSR
API and a prepared `sparse_lu_factorization`; the latter two rebuild their
internal adapters and schedules per solve. These paths also differ in
validation and residual handling. It reports matrix and factor
nonzeros, operator and preconditioner counts, true relative residual and
relative solution error. It fails on factorization or convergence errors.
Compare optimized builds using the same machine, compiler, thread count,
arguments, and environment; repeat measurements to account for timing noise.
It reports the configured maximum and the actual size of a probe OpenMP team,
and the number and maximum width of forward/backward levels, including how many
have at least 256 rows. A probe team does not guarantee every later team has
the same size. It also reports levels eligible for parallelism by the work
estimate, irrespective of runtime team restrictions. Set `OMP_NUM_THREADS` to compare serial and parallel execution. This benchmark
does not change solver defaults or claim to represent every finite-element matrix.

The accompanying synthetic level benchmark isolates triangular substitution:

```powershell
.\build\gfortran-release-static\benchmarks\gmres\linalg_level_benchmark.exe 256 256 1 100
.\build\gfortran-release-static\benchmarks\gmres\linalg_level_benchmark.exe 1024 65 64 100
.\build\gfortran-release-static\benchmarks\gmres\linalg_level_benchmark.exe 4096 16 8 100 outer
.\build\gfortran-release-static\benchmarks\gmres\linalg_level_benchmark.exe 256 256 1 100 normal 0
```

Its arguments are level width, depth, off-diagonal degree, repetitions,
mode (`normal` or `outer`), and minimum parallel work; defaults are
`256 256 1 100 normal 262144`. The order is
width times depth. Each row references up to `degree` previous and following
levels, and the manufactured right-hand side is computed independently of
the tested solve. Degree zero generates a diagonal factor with one level.
`outer` runs independent solves concurrently in an OpenMP team with a shared,
read-only schedule and reports both wall time per batch and wall time divided
by the number of solves as a throughput measure. It allocates one solution
vector per maximum thread. It checks every solution against the known answer.

For example, to repeat the multithread measurements with up to four threads:

```powershell
$env:OMP_DYNAMIC = "FALSE"
$env:OMP_THREAD_LIMIT = "4"
$env:OMP_MAX_ACTIVE_LEVELS = "1"
$env:OMP_PROC_BIND = "FALSE"
$env:MKL_NUM_THREADS = "1"
$env:OPENBLAS_NUM_THREADS = "1"
foreach ($threads in 1, 2, 4) {
    $env:OMP_NUM_THREADS = "$threads"
    .\build\gfortran-release-static\benchmarks\gmres\linalg_gmres_benchmark.exe 160 convection 20 100
    .\build\gfortran-release-static\benchmarks\gmres\linalg_gmres_benchmark.exe 256 chains 20 100
}
```

## Example measurement

On one Windows run with gfortran 15.2, a Release build, one OpenMP thread,
and two GMRES repetitions, the following times were observed before and after
the narrow-level fast path. These are illustrative, not performance guarantees;
the timer resolution and system load matter for these short solves.

| Problem | ILUT apply before / after (ms) | GMRES before / after (ms) | Matvecs / applies |
| --- | ---: | ---: | ---: |
| 80 diffusion | 5.14 / 0.080 | 71-74 / 4 | 14 / 12 |
| 160 convection | 11.03 / 0.675 | 135-165 / 21-25 | 14 / 12 |

The relative residuals were unchanged at approximately `5.15e-9` and
`6.16e-9`, respectively. The two problems differ, so compare before and after
within each row rather than comparing rows against each other.

## Multithread measurements and scheduling

These runs used gfortran 15.2 Release and Windows on an i7-4790K (four physical
cores, eight logical processors). For each process, `OMP_NUM_THREADS` was set
to 1, 2, or 4, with `OMP_DYNAMIC=FALSE`, `OMP_THREAD_LIMIT=4`,
`OMP_MAX_ACTIVE_LEVELS=1`, `OMP_PROC_BIND=FALSE`, and `MKL_NUM_THREADS=1`.
The observed probe teams matched the requested sizes. The runtime reported
that affinity binding is unsupported, so the OS could schedule threads on
shared cores; other users and processes could also contend for CPU time. These
controls do not prove the machine as a whole was free of oversubscription.

The table compares the initial 256-row ILUT fast path with an isolated control build
using the former per-level OpenMP `if` directive for both triangular sweeps.
The builds otherwise used the
same solver and benchmark source. For each multithreaded configuration, runs
were interleaved control/256-row/256-row/control; each run used 20 solves and
100 repeated ILUT applications. Times are ranges of run means in milliseconds.

| Problem | Threads | ILUT apply control / 256-row path | GMRES control / 256-row path |
| --- | ---: | ---: | ---: |
| 80 diffusion | 2 | 4.88-5.66 / 0.080 | 65.55-65.90 / 5.40-6.00 |
| 80 diffusion | 4 | 4.95-5.50 / 0.070-0.080 | 70.30-71.25 / 5.60-5.80 |
| 160 convection | 2 | 10.49-10.67 / 0.41-0.45 | 141.05-145.65 / 16.45-17.85 |
| 160 convection | 4 | 10.54-11.12 / 0.42-0.43 | 145.55-147.05 / 16.40-19.25 |

These improvements are relative to the former scheduling implementation at
the **same** thread count, not speedup from adding threads. Both problems
performed 14 matrix products and 12 ILUT applications, with unchanged relative
residuals of approximately `5.15e-9` and `6.16e-9`, respectively. The widest
triangular levels were 16 and 32 rows, respectively, so none reached the
then-current 256-row threshold. In two one-thread 256-row-path runs, mean GMRES times
were 2.80-2.85 ms and 19.05-19.75 ms, respectively; the smaller problem was
slower with more threads.

At 256 convection (65,536 equations), 256-row-path mean GMRES times from two runs
of 15 solves were 58.07-68.73 ms with one thread, 67.27-68.20 ms with two,
and 63.60-64.20 ms with four. All ran 15 matrix products and 13 ILUT
applications; the relative residual was `6.26e-9`. The widest levels were 52
rows. These noisy measurements do not establish multithread scaling.

### A threshold counterexample

For four threads, the width-only kernel showed a sharp cost increase
at the 256-row threshold on the independent-chain problem. Each entry below is the range of two means over 100
ILUT applications; the grid size is also the number and width of levels in
each triangular sweep.

| Chain width | Equations | Levels >= 256 per sweep | ILUT apply (ms) | GMRES (ms) |
| ---: | ---: | ---: | ---: | ---: |
| 255 | 65,025 | 0 | 0.71-0.86 | 4.80 |
| 256 | 65,536 | 256 | 13.99-14.99 | 16.90-16.95 |
| 257 | 66,049 | 257 | 13.96-14.54 | 17.30-19.40 |

Each chain solve converged in one preconditioner application with a relative
residual below `2.1e-15`. At width 256, the width-only kernel entered 512 parallel
regions per application. An isolated diagnostic build that forced triangular
levels to remain serial by setting the level threshold to `huge(0)` in an
isolated source copy, while leaving the rest of GMRES multithreaded,
measured 0.96-1.11 ms per application and 4.65-4.85 ms per solve, versus
14.25-15.20 ms and 17.00-17.20 ms for the width-only build in an interleaved
four-thread comparison. This demonstrates excessive parallel-region overhead
for this pattern, not necessarily too many OS threads.

With `OMP_NUM_THREADS=4` but `OMP_THREAD_LIMIT=1`, the probe observed one
thread while `omp_get_max_threads()` still reported four. On width 256,
width-only ILUT applications averaged 3.91-4.06 ms versus 1.00-1.48 ms in the
serial-level diagnostic. The width-only gate could not guarantee that
parallel regions contained multiple threads.

### Work-aware scheduling

The triangular schedule caches per-level parallel eligibility. By default, a level must
have at least 256 rows and an estimated work of at least 262,144, where the
estimate is the number of rows plus 16 times the number of strict-lower or
strict-upper entries in that sweep. This empirical weighting also allows very
wide diagonal levels to qualify. The count stops once the threshold is met.
These are hardware-dependent heuristics, not operation counts or guarantees
that a parallel level will be faster.

Set `min_parallel_work` when constructing `ilu_preconditioner` or
`sparse_lu_factorization`, or when calling `pgmres_solve`, `pgmres_solver`,
or the low-level `msr_schedule_arrays`. The option is per instance or call;
there is no process-wide mutable setting. It must be nonnegative and defaults
to `default_triangular_parallel_work` (262144). Zero disables the work test,
but the 256-row minimum and OpenMP runtime checks still apply. Large values
favor serial levels; `huge(0)` is not an absolute serial guarantee if a level
exceeds that amount of work. For a single-threaded run set `OMP_NUM_THREADS=1`.
Invalid values produce `LA_INVALID_INPUT_ERROR` where a status is available;
constructors without a status and the low-level builder use `error stop`.
An omitted setting on `sparse_lu_factorization%update` resets it to the default.
Integrations that construct their own solvers, such as a separate diffeq
dependency, must expose or pass this option to use a nondefault value.

Schedules created manually without eligibility arrays, or with arrays whose
size no longer matches the level count, calculate eligibility on demand. A
schedule, including its eligibility metadata, must be rebuilt if the factor
structure or work threshold changes; modifying the threshold field alone does
not update cached eligibility. Public procedure signatures and derived-type
layouts changed; rebuild dependent client code against the updated library.

The solver bypasses parallel regions if the configured maximum thread count
is one, the thread limit is no greater than the current team size, or the
maximum active nesting level has been reached. Explicitly enabled nested
parallelism is retained when capacity allows. The OpenMP runtime
may still reduce teams because of dynamic adjustment, thread limits, or other
concurrent work; these checks do not guarantee that every team has multiple
threads or prevent machine-wide oversubscription. Limit nested work with
`OMP_MAX_ACTIVE_LEVELS` and choose `OMP_THREAD_LIMIT` and thread counts for the
application and machine.

On the machine and settings above, interleaved width-only/work-aware/work-aware/
width-only Release runs used 100 synthetic solves per run. Values are ranges
of run means in milliseconds; the first three columns specify the synthetic
arguments. This comparison uses the integrated work-aware kernel and a
separately built width-only control:

| Width x depth, degree | Threads | Width-only (ms) | Work-aware (ms) |
| --- | ---: | ---: | ---: |
| 256 x 256, 1 | 2 | 13.27-13.98 | 0.23-0.24 |
| 256 x 256, 1 | 4 | 13.62-13.96 | 0.24 |
| 1024 x 65, 64 | 2 | 12.32-12.39 | 11.26-11.58 |
| 1024 x 65, 64 | 4 | 8.52-8.73 | 8.25-9.83 |
| 4096 x 16, 8 | 4 | 1.71-1.73 | 1.53-1.56 |
| 32768 x 8, 7 | 4 | 3.27-3.30 | 3.26-3.33 |
| 8192 x 2, 0 | 4 | 0.09 | 0.03 |

Maximum solution errors matched at displayed precision and were at most
`2.0e-15`. The work-aware path kept 49 of 65 levels per sweep eligible for
the dense-row case and 7 of 8 for the very wide case. The four-thread dense
results are variable and include a slower run; a regression on other matrices
or runtimes is possible. In a separate diagnostic, keeping one persistent
OpenMP team across the 256 x 256, degree-1 sweeps still took 13.20-13.53 ms
versus 0.275-0.400 ms for serial levels: barriers alone were costly here.
For diagonal factors, 65,536 rows took 0.127-0.129 ms with one thread versus
0.161-0.230 ms with four, whereas 262,144 rows took 0.670-0.675 ms versus
0.520-0.535 ms. Those measurements motivated including rows in the estimate
without treating a modest diagonal level like a dense one.

For 256 chains with four threads and 30 solves/100 applications per run,
the width-only/work-aware ABBA comparison measured 14.24-14.64 / 0.91-1.13 ms
per ILUT application and 17.97-19.30 / 4.90-5.00 ms per GMRES solve. Both
used 3 matvecs and 1 application, with relative residual `1.1430e-15`.
Schedule construction increased from 1.10-1.13 to 1.43-1.53 ms in that batch;
cached metadata costs setup time and memory, but can be reused with the
unchanged factor structure. For 160 convection, solve times were
17.93-18.50 / 17.70-18.57 ms, with identical 14 matvecs, 12 applications,
and residual `6.1573e-9`; there is no established speedup there.

For 4096 x 16, degree 8, with `OMP_NUM_THREADS=4` and
`OMP_THREAD_LIMIT=1`, width-only/work-aware solve times were 1.42 /
1.07-1.12 ms. With four concurrent outer solves and nested parallelism
disabled, wall time per batch was 2.26-2.33 / 1.63-1.69 ms. Enabling two
active levels with two outer threads and a four-thread limit also produced
correct results; actual nested team sizes remain runtime-dependent.
When the two-thread outer team exhausted `OMP_THREAD_LIMIT=2`, two
non-interleaved batches with nesting enabled took 1.62-2.01 ms before the
team-size guard and 1.07-1.40 ms after it. This is noisy supporting evidence,
not an isolated speedup estimate.
All timings are illustrative on this shared machine and need validation on
the target finite-element workload and other OpenMP implementations.

For an example of tuning, four-thread ABBA runs of the configurable synthetic
benchmark measured the following means (100 solves per run):

| Width x depth, degree | Threshold | Eligible levels per sweep | Mean solve (ms) |
| --- | ---: | ---: | ---: |
| 256 x 256, 1 | 0 | 256 | 16.12-16.13 |
| 256 x 256, 1 | 262144 | 0 | 0.26 |
| 1024 x 65, 64 | 262144 | 49 | 8.68-9.65 |
| 1024 x 65, 64 | `huge(0)` | 0 | 12.78-12.83 |

The maximum solution errors matched at displayed precision. In a separate
256-chain GMRES ABBA run, threshold 0/default measured 14.99-16.07 /
1.40-1.83 ms per ILUT application and 20.45-25.55 / 5.40-9.15 ms per reused
operator solve; the residual and 3-matvec/1-apply counts matched. Timings
were noisy. The examples demonstrate why neither forcing all eligible levels
parallel nor effectively serializing them is universally best.
In a later batch including `sparse_lu_factorization%solve_prepared`, threshold
0/default measured 21.85-26.30 / 9.40-9.45 ms per solve, with residuals below
`1.15e-15`.

## Follow-up investigation

The following measurements used gfortran 15.2 Release, Windows, one OpenMP
thread, `OMP_DYNAMIC=FALSE`, `MKL_NUM_THREADS=1`, and the manufactured problems
above. Results are noisy on a shared machine and do not predict BDF runtime.

An isolated prototype bypassed OpenMP regions in the GMRES dot product and
scaled norm when only one thread was available. In interleaved baseline,
prototype, prototype, baseline runs of 100 solves each, mean operator solve
times were:

| Problem | Baseline (ms) | Prototype (ms) | Matvecs / ILUT applies |
| --- | ---: | ---: | ---: |
| 80 diffusion | 3.38-3.51 | 2.80-2.81 | 14 / 12 |
| 160 convection | 17.37-17.63 | 14.99-15.47 | 14 / 12 |

Residuals and errors matched the preceding table at the displayed precision.
The single-thread reduction fast path was subsequently implemented.

### Implemented reduction path and repeated solves

With the same compiler and environment, an interleaved baseline/fast-path/
fast-path/baseline run using identical benchmark code and 150 solves per run
produced the following mean operator solve times:

| Problem | Baseline (ms) | Fast path (ms) | Matvecs / ILUT applies |
| --- | ---: | ---: | ---: |
| 80 diffusion | 3.59-3.72 | 2.83-2.86 | 14 / 12 |
| 160 convection | 15.51-16.41 | 14.71-14.83 | 14 / 12 |

Both paths produced the same residuals and errors as above at the displayed
precision. These timings varied between batches, particularly on the larger
case, so they should not be treated as guaranteed speedups.
For 160 convection with two threads, a 150-solve ABBA run measured
18.42-18.47 ms before and 17.51-18.84 ms after; an earlier single fast-path
run measured 22.22 ms. The two-thread data do not establish a speedup.

For 160 convection, the fast-path runs measured these standalone mean costs:

| Operation | Time (ms) |
| --- | ---: |
| Validate CSR and ILUT storage | 0.74-0.79 |
| Copy CSR matrix | 0.63-0.65 |
| Copy ILUT factors and upper-row pointers | 0.82-0.83 |
| Build triangular schedules | 0.29 |
| Construct reusable ILUT adapter (validation, copy, schedules) | 1.87 |

The CSR API averaged 17.99-18.41 ms per solve, versus 14.71-14.83 ms for
the reused operator API. This is not a controlled caching speedup: the APIs
also differ in validation and residual handling, and measurements are noisy.
The component timings are measured separately and should not be added as an
exact prediction for a solve. Reusing an existing `csr_operator` and
`ilu_preconditioner` avoids repeated construction, but is valid only while
the operator and preconditioner remain appropriate for the problem.

For 160 convection, repeated construction of the validated, owned
preconditioner and its schedule averaged 1.81-1.88 ms; the baseline CSR API
averaged 18.33-18.50 ms per solve versus 17.37-17.63 ms for the reusable
operator API. Their different validation and residual paths mean the difference
is not an isolated measurement of schedule construction. Factorization plus
initial preparation took 58-61 ms in these runs, so reuse can matter when the
same factors remain valid.

With the same problem and 30 solves per setting, changing tolerances gave:

| Drop tolerance | GMRES tolerance | Factor nnz | Mean operator solve (ms) | ILUT applies | Relative error |
| ---: | ---: | ---: | ---: | ---: | ---: |
| `1.49e-8` | `1e-8` | 280,939 | 17.10 | 12 | `5.64e-9` |
| `1.49e-8` | `1e-6` | 280,939 | 11.97 | 9 | `1.12e-6` |
| `1e-2` | `1e-8` | 253,130 | 17.87 | 14 | `6.03e-9` |
| `1e-1` | `1e-8` | 152,641 | 36.30 | 27 | `5.65e-9` |

These are separate runs, not controlled accuracy experiments. Loosening
the residual tolerance trades accuracy for speed; more aggressive dropping
reduced factor storage but increased iteration time here. Adaptive tolerances
and reuse across changing matrices require application-level validation.
