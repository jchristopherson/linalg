! Copyright 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program test_pardiso
    !! Exercise PARDISO matrix types, reuse, aliases, and error handling.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_nan
    use omp_lib, only : omp_set_num_threads
    use linalg_sparse, only : csr_matrix, dense_to_csr, create_empty_csr_matrix
    use linalg_pardiso, only : pardiso_solver
    use linalg_eigen, only : eigen_symmetric_checked
    use linalg_iterative_solvers, only : csr_operator
    use linalg_errors, only : LA_NO_ERROR, LA_INVALID_INPUT_ERROR, &
        LA_NOT_INITIALIZED_ERROR, LA_MATRIX_FORMAT_ERROR, &
        LA_POSITIVE_DEFINITE_ERROR, LA_SINGULAR_MATRIX_ERROR
    implicit none
    type(csr_matrix) :: a, altered
    type(pardiso_solver) :: solver, alias
    type(csr_operator) :: stiffness, mass
    real(real64), allocatable :: vals(:), vecs(:,:)
    real(real64) :: dense(4,4), exact(4), b(4), x(4), tmpval
    integer :: flag, i, left, right, tmp, errors, arpack_status, inner_status

    call omp_set_num_threads(2)
    exact = [1.0d0, 2.0d0, -1.0d0, 0.5d0]
    dense = 0.0d0
    do i = 1, 4
        dense(i,i) = 4.0d0
        if (i < 4) then
            dense(i,i+1) = -1.0d0
            dense(i+1,i) = -1.0d0
        end if
    end do
    a = dense_to_csr(dense)
    do i = 1, 4
        left = a%row_indices(i)
        right = a%row_indices(i+1)-1
        do while (left < right)
            tmp = a%column_indices(left)
            a%column_indices(left) = a%column_indices(right)
            a%column_indices(right) = tmp
            tmpval = a%values(left)
            a%values(left) = a%values(right)
            a%values(right) = tmpval
            left = left+1
            right = right-1
        end do
    end do
    b = matmul(dense,exact)
    call solver%analyze(a,flag,matrix_type='positive_definite')
    if (flag /= LA_NO_ERROR) error stop 'SPD analysis failed'
    call solver%solve(b,x,flag)
    if (flag /= LA_NOT_INITIALIZED_ERROR .or. .not.all(ieee_is_nan(x))) &
        error stop 'Missing factors were accepted'
    call solver%factor(a,flag)
    if (flag /= LA_NO_ERROR) error stop 'SPD factor failed'
    call solver%solve(b,x,flag)
    if (flag /= LA_NO_ERROR .or. maxval(abs(x-exact)) > 1.0d-12) &
        error stop 'SPD solve failed'
    altered = a
    altered%values = 2.0d0*altered%values
    call solver%factor(altered,flag)
    if (flag /= LA_NO_ERROR) error stop 'SPD refactor failed'
    errors = 0
    !$omp parallel private(x,flag) reduction(+:errors) num_threads(2)
    call solver%solve(2.0d0*b,x,flag)
    if (flag /= LA_NO_ERROR .or. maxval(abs(x-exact)) > 1.0d-12) &
        errors = errors+1
    !$omp end parallel
    if (errors /= 0) error stop 'Concurrent solves failed'
    altered%values(1) = altered%values(1)+1.0d0
    call solver%factor(altered,flag)
    if (flag /= LA_MATRIX_FORMAT_ERROR .or. solver%is_factored()) &
        error stop 'Nonsymmetric values were accepted'
    call solver%factor(a,flag)
    if (flag /= LA_NO_ERROR) error stop 'Recovery from failed factor failed'
    alias = solver
    call alias%release(flag)
    if (flag /= LA_NO_ERROR .or. solver%is_analyzed()) &
        error stop 'Released alias remained valid'
    call solver%solve(b,x,flag)
    if (flag /= LA_NOT_INITIALIZED_ERROR) error stop 'Stale handle accepted'
    call solver%analyze(a,flag,matrix_type='invalid')
    if (flag /= LA_INVALID_INPUT_ERROR) error stop 'Invalid type accepted'
    altered = create_empty_csr_matrix(4,4,0)
    altered%row_indices = 1
    call solver%analyze(altered,flag)
    if (flag /= LA_SINGULAR_MATRIX_ERROR) error stop 'Empty matrix accepted'

    dense = 0.0d0
    dense(1,1) = -2.0d0
    dense(2,2) = 3.0d0
    dense(3,3) = -4.0d0
    dense(4,4) = 5.0d0
    dense(1,2) = 1.0d0
    dense(2,1) = 1.0d0
    a = dense_to_csr(dense)
    b = matmul(dense,exact)
    call solver%analyze(a,flag,matrix_type='symmetric_indefinite')
    if (flag /= LA_NO_ERROR) error stop 'Indefinite analysis failed'
    call solver%factor(a,flag)
    if (flag /= LA_NO_ERROR) error stop 'Indefinite factor failed'
    call solver%solve(b,x,flag)
    if (flag /= LA_NO_ERROR .or. maxval(abs(x-exact)) > 1.0d-12) &
        error stop 'Indefinite solve failed'
    call solver%analyze(a,flag,matrix_type='positive_definite')
    if (flag /= LA_NO_ERROR) error stop 'Indefinite SPD analysis failed'
    call solver%factor(a,flag)
    if (flag /= LA_POSITIVE_DEFINITE_ERROR .or. solver%is_factored()) &
        error stop 'Indefinite matrix was accepted as positive definite'
    if (solver%backend_status() /= -4) &
        error stop 'PARDISO factor error was not retained'
    altered = a
    altered%values = abs(altered%values)
    call solver%factor(altered,flag)
    if (flag /= LA_NO_ERROR) error stop 'Recovery after SPD failure failed'

    dense(2,1) = 2.0d0
    a = dense_to_csr(dense)
    b = matmul(dense,exact)
    call solver%analyze(a,flag,matrix_type='general')
    if (flag /= LA_NO_ERROR) error stop 'General analysis failed'
    call solver%factor(a,flag)
    if (flag /= LA_NO_ERROR) error stop 'General factor failed'
    call solver%solve(b,x,flag)
    if (flag /= LA_NO_ERROR .or. maxval(abs(x-exact)) > 1.0d-12) &
        error stop 'General solve failed'
    call solver%release(flag)
    if (flag /= LA_NO_ERROR) error stop 'Release failed'

    dense = 0.0d0
    do i = 1, 4
        dense(i,i) = real(i,real64)
    end do
    stiffness = csr_operator(dense_to_csr(dense))
    do i = 1, 4
        dense(i,i) = 1.0d0
    end do
    mass = csr_operator(dense_to_csr(dense))
    do i = 1, 4
        dense(i,i) = real(i,real64)-2.5d0
    end do
    a = dense_to_csr(dense)
    call solver%analyze(a,flag,matrix_type='symmetric_indefinite')
    if (flag /= LA_NO_ERROR) error stop 'Shifted analysis failed'
    call solver%factor(a,flag)
    if (flag /= LA_NO_ERROR) error stop 'Shifted factor failed'
    call eigen_symmetric_checked(stiffness,mass,solver,1,2.5d0,vals,vecs, &
        flag,arpack_status,inner_status,ncv=4,tol=1.0d-12)
    if (flag /= LA_NO_ERROR) error stop 'PARDISO shift-invert eigen failed'
    if (min(abs(vals(1)-2.0d0),abs(vals(1)-3.0d0)) > 1.0d-10) &
        error stop 'PARDISO shift-invert eigenvalue is inaccurate'
    call solver%release(flag)
    if (flag /= LA_NO_ERROR) error stop 'Shifted release failed'
    block
        type(pardiso_solver) :: handles(2)
        call handles(1)%analyze(a,flag,matrix_type='symmetric_indefinite')
        if (flag /= LA_NO_ERROR) error stop 'Array handle analysis failed'
        alias = handles(1)
    end block
    if (alias%is_analyzed()) error stop 'Array handle was not finalized'
end program
