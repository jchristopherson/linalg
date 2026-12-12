! SPDX-License-Identifier: MIT
module checked_eigen_test_objects
    !! Diagonal operators and an optionally failing prepared solver.
    use iso_fortran_env, only : real64
    use linalg_linear_operators, only : linear_operator, checked_linear_solver
    implicit none
    type, extends(linear_operator) :: diagonal_operator
        !! Diagonal test operator.
        real(real64), allocatable :: diagonal(:)
        real(real64) :: coupling = 0d0
    contains
        procedure :: size => operator_size
        procedure :: apply => operator_apply
    end type
    type, extends(checked_linear_solver) :: diagonal_solver
        !! Exact diagonal solver with controllable failure.
        real(real64), allocatable :: diagonal(:)
        real(real64) :: coupling = 0d0
        logical :: fail = .false.
    contains
        procedure :: size => solver_size
        procedure :: solve => solver_solve
    end type
contains
    pure function operator_size(this, dim) result(n)
        !! Return the operator dimension.
        class(diagonal_operator), intent(in) :: this
            !! Operator.
        integer, intent(in) :: dim
            !! Dimension.
        integer :: n
        n = size(this%diagonal)
    end function
    subroutine operator_apply(this, x, y)
        !! Apply the diagonal operator.
        class(diagonal_operator), intent(in) :: this
            !! Operator.
        real(real64), intent(in) :: x(:)
            !! Input.
        real(real64), intent(out) :: y(:)
            !! Product.
        y = this%diagonal*x
        y(1) = y(1)+this%coupling*x(4)
        y(4) = y(4)+this%coupling*x(1)
    end subroutine
    pure function solver_size(this, dim) result(n)
        !! Return the solver dimension.
        class(diagonal_solver), intent(in) :: this
            !! Solver.
        integer, intent(in) :: dim
            !! Dimension.
        integer :: n
        n = size(this%diagonal)
    end function
    subroutine solver_solve(this, rhs, x, status)
        !! Solve the diagonal system or return the requested failure.
        class(diagonal_solver), intent(in) :: this
            !! Solver.
        real(real64), intent(in) :: rhs(:)
            !! Right-hand side.
        real(real64), intent(out) :: x(:)
            !! Solution.
        integer, intent(out) :: status
            !! Zero on success, otherwise a test status.
        real(real64) :: determinant
        status = 0
        if (this%fail) then
            status = 42
            return
        end if
        x = rhs/this%diagonal
        determinant = this%diagonal(1)*this%diagonal(4)-this%coupling**2
        x(1) = (this%diagonal(4)*rhs(1)-this%coupling*rhs(4))/determinant
        x(4) = (this%diagonal(1)*rhs(4)-this%coupling*rhs(1))/determinant
    end subroutine
end module

program test_checked_eigen
    !! Check recoverable shifted generalized eigenpair computations.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use linalg_eigen, only : eigen_symmetric_checked
    use linalg_errors, only : LA_NO_ERROR, LA_INVALID_INPUT_ERROR, &
        LA_INVALID_OPERATION_ERROR, LA_CONVERGENCE_ERROR
    use checked_eigen_test_objects
    implicit none
    type(diagonal_operator) :: a, b
    type(diagonal_solver) :: solver
    real(real64), allocatable :: vals(:), vecs(:,:)
    real(real64) :: residual(4)
    integer :: flag, arpack_status, inner_status, i

    a%diagonal = [1d0,4d0,9d0,10d0]
    b%diagonal = [1d0,1d0,1d0,0d0]
    solver%diagonal = a%diagonal+b%diagonal
    call eigen_symmetric_checked(a,b,solver,2,-1d0,vals,vecs,flag, &
        arpack_status,inner_status,ncv=3,tol=1d-12)
    if (flag /= LA_NO_ERROR) then
        print *, 'status:', flag, arpack_status, inner_status
        error stop 'Shifted eigensolve failed'
    end if
    if (maxval(abs(vals-[1d0,4d0])) > 1d-9) error stop 'Wrong eigenvalues'
    do i = 1, 2
        if (norm2(a%diagonal*vecs(:,i)-vals(i)*b%diagonal*vecs(:,i)) > 1d-9) &
            error stop 'Wrong eigenvector'
    end do
    a%diagonal(1) = 2d0
    a%coupling = 2d0
    solver%diagonal = a%diagonal+b%diagonal
    solver%coupling = a%coupling
    call eigen_symmetric_checked(a,b,solver,2,-1d0,vals,vecs,flag, &
        arpack_status,inner_status,ncv=3,tol=1d-12)
    if (flag /= LA_NO_ERROR) error stop 'Coupled massless eigensolve failed'
    if (maxval(abs(vals-[1.6d0,4d0])) > 1d-9) error stop 'Wrong coupled eigenvalues'
    do i = 1, 2
        call a%apply(vecs(:,i),residual)
        residual = residual-vals(i)*b%diagonal*vecs(:,i)
        if (norm2(residual) > 1d-9) error stop 'Wrong coupled eigenvector'
    end do
    a%coupling = 0d0
    a%diagonal = [-2d0,1d0,4d0,9d0]
    b%diagonal = 1d0
    solver%coupling = 0d0
    solver%diagonal = a%diagonal+3d0*b%diagonal
    call eigen_symmetric_checked(a,b,solver,2,-3d0,vals,vecs,flag, &
        arpack_status,inner_status,tol=1d-12)
    if (flag /= LA_NO_ERROR) error stop 'Indefinite stiffness eigensolve failed'
    if (maxval(abs(vals-[-2d0,1d0])) > 1d-9) error stop 'Negative eigenvalue lost'
    solver%fail = .true.
    call eigen_symmetric_checked(a,b,solver,2,-1d0,vals,vecs,flag, &
        arpack_status,inner_status,ncv=4)
    if (flag /= LA_INVALID_OPERATION_ERROR .or. inner_status /= 42 .or. &
        allocated(vals) .or. allocated(vecs)) error stop 'Inner failure not reported'
    call eigen_symmetric_checked(a,b,solver,4,-1d0,vals,vecs,flag, &
        arpack_status,inner_status)
    if (flag /= LA_INVALID_INPUT_ERROR .or. allocated(vals) .or. &
        allocated(vecs)) error stop 'Invalid input not reported'
    solver%fail = .false.
    b%diagonal(1) = ieee_value(0d0, ieee_quiet_nan)
    call eigen_symmetric_checked(a,b,solver,2,-1d0,vals,vecs,flag, &
        arpack_status,inner_status,ncv=3)
    if (flag /= LA_INVALID_OPERATION_ERROR .or. allocated(vals) .or. &
        allocated(vecs)) error stop 'Nonfinite product not reported'
    a%diagonal = [(real(i*i,real64), i=1,30)]
    b%diagonal = [(1d0, i=1,30)]
    solver%diagonal = a%diagonal+b%diagonal
    call eigen_symmetric_checked(a,b,solver,2,-1d0,vals,vecs,flag, &
        arpack_status,inner_status,ncv=3,maxiter=1,tol=1d-14)
    if (flag /= LA_CONVERGENCE_ERROR .or. arpack_status == 0 .or. &
        allocated(vals) .or. allocated(vecs)) error stop 'Nonconvergence not reported'
end program
