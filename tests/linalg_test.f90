! linalg_test.f90
! SPDX-License-Identifier: MIT

! A testing application.
program main
    use test_qr
    use test_svd_ops
    use test_least_squares
    use test_mtx_inverse
    use test_cholesky
    use test_eigen
    use test_misc
    use test_lu
    use test_sort
    use test_lq
    use test_sparse
    use test_rz

    ! Local Variables
    logical :: rst
    integer :: flag
    character(len = 64) :: validation_case

    ! Initialization
    flag = 0
    if (command_argument_count() > 0) then
        call get_command_argument(1, validation_case)
        select case (trim(validation_case))
        case ("basic_utility_edges")
            rst = test_basic_utility_edges()
        case ("pseudoinverse_edge_cases")
            rst = test_pseudoinverse_edge_cases()
        case ("complex_rank_deficient_pseudoinverse")
            rst = test_complex_rank_deficient_pseudoinverse()
        case ("zero_matrix_pseudoinverse")
            rst = test_zero_matrix_pseudoinverse()
        case ("least_squares_shapes")
            rst = test_least_squares_shapes()
        case ("least_squares_rank_deficient")
            rst = test_least_squares_rank_deficient()
        case ("rz_square")
            rst = test_rz_square()
        case ("sort_index_edges")
            rst = test_sort_index_edges()
        case ("eigen_asymm")
            rst = test_eigen_asymm()
        case ("eigen_gen")
            rst = test_eigen_gen()
        case ("triangular_solve")
            rst = test_tri_mtx_solve_1()
            if (.not.test_tri_mtx_solve_1_cmplx()) rst = .false.
        case ("csr_eigen_bad_restart", "csr_eigen_bad_budget", "csr_eigen_budget_exhausted")
            call run_eigen_csr_gmres_error_case(trim(validation_case))
            stop 0
        case default
            call run_csr_solver_error_case(trim(validation_case))
            stop 0
        end select
        if (.not.rst) stop 1
        stop 0
    end if

    ! Misc. Item Tests
    rst = test_diagonal_mtx_mult()
    if (.not.rst) flag = 1

    rst = test_diagonal_mtx_mult_cmplx()
    if (.not.rst) flag = 2

    rst = test_rank1_update()
    if (.not.rst) flag = 3

    rst = test_rank1_update_cmplx()
    if (.not.rst) flag = 4
    
    rst = test_rank()
    if (.not.rst) flag = 5
    
    rst = test_tri_mtx_mult_1()
    if (.not.rst) flag = 6

    rst = test_tri_mtx_mult_1_cmplx()
    if (.not.rst) flag = 7
    
    rst = test_tri_mtx_mult_2()
    if (.not.rst) flag = 8

    rst = test_tri_mtx_mult_2_cmplx()
    if (.not.rst) flag = 9

    rst = test_mtx_mult_1()
    if (.not.rst) flag = 10

    rst = test_mtx_mult_1_cmplx()
    if (.not.rst) flag = 11

    rst = test_tri_mtx_solve_1()
    if (.not.rst) flag = 12

    rst = test_tri_mtx_solve_1_cmplx()
    if (.not.rst) flag = 13

    rst = test_basic_utility_edges()
    if (.not.rst) flag = 145
    
    ! LU Factorization Tests
    rst = test_lu_factor()
    if (.not.rst) flag = 14
    
    rst = test_lu_solve()
    if (.not.rst) flag = 15

    rst = test_lu_factor_cmplx()
    if (.not.rst) flag = 16

    rst = test_lu_solve_cmplx()
    if (.not.rst) flag = 17
    

    ! QR Factorization Tests
    rst = test_qr_factor()
    if (.not.rst) flag = 18

    rst = test_qr_factor_cmplx()
    if (.not.rst) flag = 19
    
    rst = test_qr_factor_od()
    if (.not.rst) flag = 20

    rst = test_qr_factor_od_cmplx()
    if (.not.rst) flag = 21
    
    rst = test_qr_factor_ud()
    if (.not.rst) flag = 22

    rst = test_qr_factor_ud_cmplx()
    if (.not.rst) flag = 23
    
    rst = test_qr_mult()
    if (.not.rst) flag = 24

    rst = test_qr_mult_cmplx()
    if (.not.rst) flag = 25
    
    rst = test_qr_mult_od()
    if (.not.rst) flag = 26

    rst = test_qr_mult_od_cmplx()
    if (.not.rst) flag = 27
    
    rst = test_qr_mult_ud()
    if (.not.rst) flag = 28

    rst = test_qr_mult_ud_cmplx()
    if (.not.rst) flag = 29
    
    rst = test_qr_mult_right()
    if (.not.rst) flag = 30

    rst = test_qr_mult_right_cmplx()
    if (.not.rst) flag = 31
    
    rst = test_qr_mult_right_od()
    if (.not.rst) flag = 32

    rst = test_qr_mult_right_od_cmplx()
    if (.not.rst) flag = 33
    
    rst = test_qr_mult_right_ud()
    if (.not.rst) flag = 34

    rst = test_qr_mult_right_ud_cmplx()
    if (.not.rst) flag = 35
    
    rst = test_qr_mult_vector()
    if (.not.rst) flag = 36

    rst = test_qr_mult_vector_cmplx()
    if (.not.rst) flag = 37
    
    rst = test_qr_solve_no_pivot()
    if (.not.rst) flag = 38

    rst = test_qr_solve_no_pivot_cmplx()
    if (.not.rst) flag = 39
    
    rst = test_qr_solve_pivot()
    if (.not.rst) flag = 40

    rst = test_qr_solve_pivot_cmplx()
    if (.not.rst) flag = 41

    rst = test_qr_solve_pivot_od()
    if (.not.rst) flag = 42

    rst = test_qr_solve_pivot_od_cmplx()
    if (.not.rst) flag = 43
    
    rst = test_qr_solve_pivot_ud()
    if (.not.rst) flag = 44

    rst = test_qr_solve_pivot_ud_cmplx()
    if (.not.rst) flag = 45
    
    rst = test_qr_update_1()
    if (.not.rst) flag = 46

    rst = test_qr_update_1_cmplx()
    if (.not.rst) flag = 47
    
    ! SVD Tests
    rst = test_svd()
    if (.not.rst) flag = 48

    rst = test_svd_cmplx()
    if (.not.rst) flag = 49
    
    rst = test_svd_od()
    if (.not.rst) flag = 49

    rst = test_svd_od_cmplx()
    if (.not.rst) flag = 50
    
    rst = test_svd_ud()
    if (.not.rst) flag = 51

    rst = test_svd_ud_cmplx()
    if (.not.rst) flag = 52
    
    ! Matrix Inverse Tests
    rst = test_pinv()
    if (.not.rst) flag = 53
    
    rst = test_pinv_od()
    if (.not.rst) flag = 54
    
    rst = test_inv()
    if (.not.rst) flag = 55

    rst = test_pinv_cmplx()
    if (.not.rst) flag = 56

    rst = test_pinv_od_cmplx()
    if (.not.rst) flag = 57

    rst = test_pinv_ud_cmplx()
    if (.not.rst) flag = 58

    rst = test_inv_cmplx()
    if (.not.rst) flag = 59
    
    ! Cholesky Factorization Tests
    rst =  test_cholesky_factor()
    if (.not.rst) flag = 60

    rst = test_cholesky_factorization_type()
    if (.not.rst) flag = 128

    rst = test_cholesky_factor_cmplx()
    if (.not.rst) flag = 61
    
    rst = test_cholesky_rank1_update()
    if (.not.rst) flag = 62

    rst = test_cholesky_rank1_update_cmplx()
    if (.not.rst) flag = 63
    
    rst = test_cholesky_rank1_downdate()
    if (.not.rst) flag = 64

    rst = test_cholesky_rank1_downdate_cmplx()
    if (.not.rst) flag = 65
    
    ! Eigenvalue/Eigenvector Tests
    rst = test_eigen_symm()
    if (.not.rst) flag = 66
    
    rst = test_eigen_asymm()
    if (.not.rst) flag = 67

    rst = test_eigen_asymm_cmplx()
    if (.not.rst) flag = 68
    
    rst = test_eigen_gen()
    if (.not.rst) flag = 69

    ! Sorting Tests
    rst = test_dbl_ascend_sort()
    if (.not.rst) flag = 70

    rst = test_ascend_sort_cmplx()
    if (.not.rst) flag = 71

    rst = test_dbl_descend_sort()
    if (.not.rst) flag = 72

    rst = test_descend_sort_cmplx()
    if (.not.rst) flag = 73

    ! LQ Factorization Tests
    rst = test_lq_factor()
    if (.not.rst) flag = 74

    rst = test_lq_factor_ud()
    if (.not.rst) flag = 75

    rst = test_lq_factor_cmplx()
    if (.not.rst) flag = 76

    rst = test_lq_factor_ud_cmplx()
    if (.not.rst) flag = 77

    rst = test_lq_mult()
    if (.not.rst) flag = 78

    rst = test_lq_mult_ud()
    if (.not.rst) flag = 79

    rst = test_lq_mult_cmplx()
    if (.not.rst) flag = 80

    rst = test_lq_mult_cmplx_ud()
    if (.not.rst) flag = 81

    rst = test_lq_mult_right()
    if (.not.rst) flag = 82

    rst = test_lq_mult_right_cmplx()
    if (.not.rst) flag = 83

    rst = test_lq_mult_right_ud()
    if (.not.rst) flag = 84

    rst = test_lq_mult_right_cmplx_ud()
    if (.not.rst) flag = 85

    ! Banded Matrices
    rst = test_banded_mtx_mult_dbl()
    if (.not.rst) flag = 86

    rst = test_banded_mtx_mult_cmplx()
    if (.not.rst) flag = 87

    rst = test_band_diag_mtx_mult_dbl()
    if (.not.rst) flag = 88

    rst = test_band_diag_mtx_mult_cmplx()
    if (.not.rst) flag = 89

    ! Sparse Matrices
    rst = test_csr_1()
    if (.not.rst) flag = 90

    rst = test_csr_mult_1()
    if (.not.rst) flag = 91

    rst = test_csr_mult_2()
    if (.not.rst) flag = 92

    rst = test_csr_add_1()
    if (.not.rst) flag = 93

    rst = test_csr_subtract_1()
    if (.not.rst) flag = 94

    rst = test_csr_scalar_mult_1()
    if (.not.rst) flag = 95

    rst = test_csr_scalar_divide_1()
    if (.not.rst) flag = 96

    rst = test_csr_transpose_1()
    if (.not.rst) flag = 97

    rst = test_csr_diag_mult_1()
    if (.not.rst) flag = 98

    rst = test_csr_diag_mult_2()
    if (.not.rst) flag = 99

    rst = test_csr_sparse_direct_solve_1()
    if (.not.rst) flag = 100

    rst = test_diag_to_csr_1()
    if (.not.rst) flag = 101

    rst = test_banded_to_csr_1()
    if (.not.rst) flag = 102

    rst = test_extract_diagonal_csr_1()
    if (.not.rst) flag = 103

    rst = test_msr_1()
    if (.not.rst) flag = 104

    rst = test_csr_lu_factor_1()
    if (.not.rst) flag = 105

    rst = test_pgmres_1()
    if (.not.rst) flag = 106

    ! More Tests
    rst = test_int32_ascend_sort()
    if (.not.rst) flag = 107

    rst = test_sort_index_edges()
    if (.not.rst) flag = 146

    ! V1.8.8 Additions
    rst = test_qr_solve_no_pivot_vec()
    if (.not.rst) flag = 108

    rst = test_qr_solve_no_pivot_cmplx_vec()
    if (.not.rst) flag = 109

    rst = test_qr_solve_pivot_vec()
    if (.not.rst) flag = 110

    rst = test_qr_solve_pivot_cmplx_vec()
    if (.not.rst) flag = 111

    rst = test_qr_solve_pivot_od_vec()
    if (.not.rst) flag = 112

    rst = test_qr_solve_pivot_od_cmplx_vec()
    if (.not.rst) flag = 113

    rst = test_qr_solve_pivot_ud_vec()
    if (.not.rst) flag = 114

    rst = test_qr_solve_pivot_ud_cmplx_vec()
    if (.not.rst) flag = 115

    rst = test_qr_solve_no_pivot_od()
    if (.not.rst) flag = 116

    rst = test_qr_solve_no_pivot_od_vec()
    if (.not.rst) flag = 117

    rst = test_qr_solve_no_pivot_od_cmplx()
    if (.not.rst) flag = 118

    rst = test_qr_solve_no_pivot_od_cmplx_vec()
    if (.not.rst) flag = 119

    ! Version 2.0.0 Additions
    rst = test_rz_factor()
    if (.not.rst) flag = 120

    rst = test_rz_factor_cmplx()
    if (.not.rst) flag = 121

    rst = test_rz_square()
    if (.not.rst) flag = 144

    ! ARPACK-Based Sparse Eigen Solvers
    rst = test_csr_eigen_symm_1()
    if (.not.rst) flag = 122

    rst = test_csr_eigen_asymm_1()
    if (.not.rst) flag = 123

    rst = test_csr_eigen_gen_symm_1()
    if (.not.rst) flag = 124

    rst = test_csr_eigen_gen_asymm_1()
    if (.not.rst) flag = 125

    ! LU factorization object tests
    rst = test_lu_factorization_type()
    if (.not.rst) flag = 126

    ! QR factorization object tests
    rst = test_qr_factorization_type()
    if (.not.rst) flag = 127

    rst = test_operator_eigen()
    if (.not.rst) flag = 128

    rst = test_sparse_lu_factorization_type()
    if (.not.rst) flag = 129

    rst = test_csr_sparse_direct_complete()
    if (.not.rst) flag = 130

    rst = test_csr_solver_validation()
    if (.not.rst) flag = 131

    rst = test_csr_sparse_lu_pivoting()
    if (.not.rst) flag = 148

    rst = test_operator_gmres()
    if (.not.rst) flag = 132

    rst = test_gmres_sparse_adapters()
    if (.not.rst) flag = 133

    rst = test_gmres_large_system()
    if (.not.rst) flag = 147

    rst = test_gmres_reduction_paths()
    if (.not.rst) flag = 149

    rst = test_svd_factorization_type()
    if (.not.rst) flag = 134

    rst = test_svd_factorization_skinny()
    if (.not.rst) flag = 135

    rst = test_svd_factorization_errors()
    if (.not.rst) flag = 136

    rst = test_svd_optional_outputs()
    if (.not.rst) flag = 137

    rst = test_svd_complex_invariants()
    if (.not.rst) flag = 138

    rst = test_svd_edge_cases()
    if (.not.rst) flag = 139

    rst = test_svd_skinny_flag_combinations()
    if (.not.rst) flag = 140

    rst = test_pseudoinverse_edge_cases()
    if (.not.rst) flag = 141

    rst = test_least_squares_shapes()
    if (.not.rst) flag = 142

    rst = test_least_squares_rank_deficient()
    if (.not.rst) flag = 143

    ! End
    if (flag /= 0) stop flag
end program
