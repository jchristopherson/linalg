! linalg.f90
! SPDX-License-Identifier: MIT

module linalg
    !! Public facade for the library's dense and sparse linear algebra APIs.
    use linalg_sparse
    use linalg_basic
    use linalg_sorting
    use linalg_eigen
    use linalg_lu
    use linalg_qr
    use linalg_tri
    use linalg_cholesky
    use linalg_lq
    use linalg_svd
    use linalg_inverse
    use linalg_least_squares
    use linalg_rz
    use linalg_types
    use linalg_linear_operators
    use linalg_iterative_solvers
    use linalg_amg
    use linalg_gmres
    use linalg_sparse_kernels
end module
