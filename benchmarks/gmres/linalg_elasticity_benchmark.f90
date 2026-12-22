! Copyright 2026 Jason Christopherson
! SPDX-License-Identifier: MIT

program linalg_elasticity_benchmark
    !! Compare sparse Cholesky and preconditioned GMRES on 3D elasticity.
    !!
    !! A regular Q1 hexahedral mesh is clamped on all exterior faces. The
    !! benchmark assembles the reduced SPD stiffness matrix, manufactures a
    !! smooth solution, and independently checks the true residual. Each run
    !! selects one method so resource-limited runs can be isolated.
    use iso_fortran_env, only : real64, int64, output_unit
    use ieee_arithmetic, only : ieee_is_finite
    use omp_lib, only : omp_get_max_threads, omp_get_num_threads, omp_get_wtime
    use linalg, only : csr_matrix, csr_operator, msr_matrix, &
        ilu_preconditioner, amg_preconditioner, iterative_solver_info, &
        sparse_direct_solver, sparse_direct_diagnostics, &
        create_empty_csr_matrix, matmul, &
        elasticity_amg_setup, lu_factor, gmres_solve, size, &
        AMG_RESTRICTION_TRANSPOSE, AMG_RESTRICTION_INDEXED, &
        AMG_RESTRICTION_SCATTER
    use linalg_errors, only : LA_NO_ERROR
#ifdef LINALG_HAVE_MKL_PARDISO
    use linalg_pardiso, only : pardiso_solver
#endif
    implicit none

    integer, parameter :: max_products = 300, restart = 30
    real(real64), parameter :: tolerance = 1.0d-8, drop_tolerance = 1.0d-3
    real(real64), parameter :: poisson = 0.3d0, young = 1.0d0
    type(csr_matrix) :: a
    type(csr_operator) :: op
    type(sparse_direct_solver) :: direct
#ifdef LINALG_HAVE_MKL_PARDISO
    type(pardiso_solver) :: pardiso
#endif
    type(sparse_direct_diagnostics) :: direct_info
    type(amg_preconditioner) :: amg
    type(ilu_preconditioner) :: ilu
    type(msr_matrix) :: factors, empty_factors
    type(iterative_solver_info) :: info
    integer, allocatable, dimension(:) :: nodes, components, ju, permutation
    real(real64), allocatable, dimension(:,:) :: coordinates
    real(real64), allocatable, dimension(:) :: exact, rhs, x, residual
    real(real64) :: stencil(3,3,3,3,3), t0, assembly_time, operator_time, &
        analysis_time, setup_time, solve_time, residual_norm, error_norm, pi
    integer(int64) :: nnz64, factor_entries, factor_bytes
    integer :: grid, n, nnz, i, j, k, dx, dy, dz, c, e, node, column, &
        row, pos, status, threads, restriction
    character(len=32) :: arg, method

    if (command_argument_count() /= 2) &
        error stop 'Usage: elasticity_benchmark grid method'
    call get_command_argument(1, arg)
    read(arg, *, iostat=status) grid
    if (status /= 0) error stop 'Invalid grid size'
    call get_command_argument(2, method)
    if (grid < 2 .or. grid > 1000) error stop 'Grid must be in [2,1000]'
    if (method /= 'amg' .and. method /= 'amg-indexed' .and. &
        method /= 'amg-scatter' .and. method /= 'ilut' .and. &
        method /= 'chol' .and. method /= 'chol-geo' .and. &
        method /= 'chol-compact' .and. method /= 'chol-geo-compact' .and. &
        method /= 'chol-mlnd' .and. method /= 'chol-mlnd-nodes' .and. &
        method /= 'pardiso') &
        error stop 'Unknown benchmark method'
#ifndef LINALG_HAVE_MKL_PARDISO
    if (method == 'pardiso') &
        error stop 'PARDISO was not enabled in this build'
#endif
    if (3_int64*grid*grid*grid > int(huge(n),int64)) &
        error stop 'Matrix order exceeds the CSR index capacity'
    n = 3*grid**3
    threads = 1
    !$omp parallel
    !$omp single
    threads = omp_get_num_threads()
    !$omp end single
    !$omp end parallel
    write(*,'(a,a)') 'method: ', trim(method)
    write(*,'(a,i0,a,i0,a,i0)') 'grid: ', grid, ', dofs: ', n, &
        ', actual threads: ', threads
    write(*,'(a,i0)') 'maximum OpenMP threads: ', omp_get_max_threads()
    write(*,'(a,es12.4,a,es12.4)') 'Young modulus: ', young, &
        ', Poisson ratio: ', poisson
    write(*,'(a,es12.4,a,i0,a,i0)') 'GMRES tolerance: ', tolerance, &
        ', restart: ', restart, ', product budget: ', max_products
    write(*,'(a,es12.4)') 'ILUT drop tolerance: ', drop_tolerance
    flush(output_unit)

    t0 = omp_get_wtime()
    call element_stencil(stencil)
    nnz64 = 0
    do k = 1, grid
        do j = 1, grid
            do i = 1, grid
                do dz = -1, 1
                    do dy = -1, 1
                        do dx = -1, 1
                            if (.not.valid_neighbor(i,j,k,dx,dy,dz)) cycle
                            nnz64 = nnz64 + int(count( &
                                stencil(:,:,dx+2,dy+2,dz+2) /= 0.0d0),int64)
                        end do
                    end do
                end do
            end do
        end do
    end do
    if (nnz64 >= int(huge(nnz),int64)) &
        error stop 'Matrix nonzeros exceed the CSR index capacity'
    nnz = int(nnz64)
    a = create_empty_csr_matrix(n,n,nnz)
    allocate(exact(n), rhs(n), nodes(n), components(n), &
        coordinates(3,grid**3))
    pi = acos(-1.0d0)
    pos = 1
    do k = 1, grid
        do j = 1, grid
            do i = 1, grid
                node = node_index(i,j,k)
                coordinates(:,node) = [real(i,real64), real(j,real64), &
                    real(k,real64)]
                do c = 1, 3
                    row = 3*(node-1)+c
                    nodes(row) = node
                    components(row) = c
                    exact(row) = sin(pi*real(i,real64)/real(grid+1,real64)) * &
                        sin(pi*real(j,real64)/real(grid+1,real64)) * &
                        sin(pi*real(k,real64)/real(grid+1,real64)) * &
                        (1.0d0 + 0.1d0*real(c,real64))
                    a%row_indices(row) = pos
                    do dz = -1, 1
                        do dy = -1, 1
                            do dx = -1, 1
                                if (.not.valid_neighbor(i,j,k,dx,dy,dz)) cycle
                                column = node_index(i+dx,j+dy,k+dz)
                                do e = 1, 3
                                    if (stencil(c,e,dx+2,dy+2,dz+2) == &
                                        0.0d0) cycle
                                    a%column_indices(pos) = 3*(column-1)+e
                                    a%values(pos) = &
                                        stencil(c,e,dx+2,dy+2,dz+2)
                                    pos = pos + 1
                                end do
                            end do
                        end do
                    end do
                end do
            end do
        end do
    end do
    a%row_indices(n+1) = pos
    if (pos /= nnz+1) error stop 'Stiffness entry count mismatch'
    rhs = matmul(a,exact)
    assembly_time = omp_get_wtime()-t0
    write(*,'(a,i0,a,f12.3)') 'matrix nnz: ', nnz, &
        ', assembly and RHS seconds: ', assembly_time
    flush(output_unit)

    analysis_time = 0.0d0
    operator_time = 0.0d0
    factor_entries = 0
    factor_bytes = 0
    select case (method)
#ifdef LINALG_HAVE_MKL_PARDISO
    case ('pardiso')
        write(*,'(a)') 'stage: PARDISO analysis'
        flush(output_unit)
        t0 = omp_get_wtime()
        call pardiso%analyze(a, status, matrix_type='positive_definite')
        analysis_time = omp_get_wtime()-t0
        if (status /= LA_NO_ERROR) &
            write(*,'(a,i0)') 'PARDISO status: ', pardiso%backend_status()
        call require_status(status, 'PARDISO analysis')
        write(*,'(a,f12.3)') 'analysis seconds: ', analysis_time
        write(*,'(a)') 'stage: PARDISO factorization'
        flush(output_unit)
        t0 = omp_get_wtime()
        call pardiso%factor(a, status)
        setup_time = omp_get_wtime()-t0
        if (status /= LA_NO_ERROR) &
            write(*,'(a,i0)') 'PARDISO status: ', pardiso%backend_status()
        call require_status(status, 'PARDISO factorization')
#endif
    case ('chol', 'chol-geo', 'chol-compact', 'chol-geo-compact', &
        'chol-mlnd', 'chol-mlnd-nodes')
        write(*,'(a)') 'stage: Cholesky analysis'
        flush(output_unit)
        t0 = omp_get_wtime()
        if (method == 'chol-geo' .or. method == 'chol-geo-compact') then
            allocate(permutation(n))
            pos = 0
            call geometric_order(1, grid, 1, grid, 1, grid)
            if (pos /= n) error stop 'Invalid geometric ordering'
            call direct%analyze(a, status, permutation=permutation, &
                matrix_type='positive_definite')
            deallocate(permutation)
        else if (method == 'chol-mlnd') then
            call direct%analyze(a, status, ordering='mlnd', &
                matrix_type='positive_definite')
        else if (method == 'chol-mlnd-nodes') then
            call direct%analyze(a, status, ordering='mlnd', &
                matrix_type='positive_definite', nodes=nodes)
        else
            call direct%analyze(a, status, ordering='nd', &
                matrix_type='positive_definite')
        end if
        analysis_time = omp_get_wtime()-t0
        direct_info = direct%get_diagnostics()
        call report_direct_info(direct_info)
        call require_status(status, 'Cholesky analysis')
        write(*,'(a,f12.3)') 'analysis seconds: ', analysis_time
        write(*,'(a)') 'stage: Cholesky factorization'
        flush(output_unit)
        t0 = omp_get_wtime()
        call direct%factor(a, status, compact_workspace= &
            method == 'chol-compact' .or. method == 'chol-geo-compact')
        setup_time = omp_get_wtime()-t0
        direct_info = direct%get_diagnostics()
        write(*,'(a,l1)') 'parallel factor path: ', direct_info%parallel_factor
        if (len_trim(direct_info%failure) > 0) &
            write(*,'(a,a)') 'Cholesky failure detail: ', &
                trim(direct_info%failure)
        call require_status(status, 'Cholesky factorization')
        factor_entries = direct%factor_nonzeros()
    case ('amg', 'amg-indexed', 'amg-scatter')
        restriction = AMG_RESTRICTION_TRANSPOSE
        if (method == 'amg-indexed') restriction = AMG_RESTRICTION_INDEXED
        if (method == 'amg-scatter') restriction = AMG_RESTRICTION_SCATTER
        write(*,'(a)') 'stage: elasticity AMG setup'
        flush(output_unit)
        t0 = omp_get_wtime()
        call elasticity_amg_setup(a, amg, status, nodes, &
            coordinates=coordinates, components=components, &
            restriction=restriction)
        setup_time = omp_get_wtime()-t0
        call require_status(status, 'elasticity AMG setup')
        write(*,'(a,i0,a,i0,a,i0)') 'AMG levels: ', amg%level_count(), &
            ', level matrix nnz: ', amg%operator_nonzeros(), &
            ', persistent array bytes: ', amg%storage_bytes()
    case ('ilut')
        allocate(ju(n))
        write(*,'(a)') 'stage: ILUT factorization'
        flush(output_unit)
        t0 = omp_get_wtime()
        call lu_factor(a, factors, ju, droptol=drop_tolerance, flag=status)
        call require_status(status, 'ILUT factorization')
        factor_entries = factors%nnz
        factor_bytes = int(size(factors%values),int64)*8_int64 + &
            (int(size(factors%indices),int64)+int(size(ju),int64))*4_int64
        ilu = ilu_preconditioner(factors, ju)
        factors = empty_factors
        deallocate(ju)
        setup_time = omp_get_wtime()-t0
    end select
    write(*,'(a,f12.3)') 'setup seconds: ', setup_time
    if (factor_entries > 0) &
        write(*,'(a,i0)') 'factor entries: ', factor_entries
    if (method == 'ilut') &
        write(*,'(a,i0)') 'ILUT factor array bytes: ', factor_bytes
    flush(output_unit)

    if (index(method, 'chol') /= 1 .and. method /= 'pardiso') then
        t0 = omp_get_wtime()
        op = csr_operator(a)
        operator_time = omp_get_wtime()-t0
        write(*,'(a,f12.3)') 'operator construction seconds: ', operator_time
    end if
    write(*,'(a)') 'stage: solve'
    flush(output_unit)
    t0 = omp_get_wtime()
    select case (method)
#ifdef LINALG_HAVE_MKL_PARDISO
    case ('pardiso')
        allocate(x(n))
        call pardiso%solve(rhs, x, status)
        if (status /= LA_NO_ERROR) &
            write(*,'(a,i0)') 'PARDISO status: ', pardiso%backend_status()
#endif
    case ('chol', 'chol-geo', 'chol-compact', 'chol-geo-compact', &
        'chol-mlnd', 'chol-mlnd-nodes')
        allocate(x(n))
        call direct%solve(rhs, x, status)
    case ('amg', 'amg-indexed', 'amg-scatter')
        call gmres_solve(op, rhs, x, preconditioner=amg, tol=tolerance, &
            im=restart, maxits=max_products, flag=status, info=info)
    case ('ilut')
        call gmres_solve(op, rhs, x, preconditioner=ilu, tol=tolerance, &
            im=restart, maxits=max_products, flag=status, info=info)
    end select
    solve_time = omp_get_wtime()-t0
    write(*,'(a,i0,a,f12.3)') 'solve status: ', status, &
        ', solve seconds: ', solve_time
    if (index(method, 'chol') /= 1 .and. method /= 'pardiso') &
        write(*,'(a,i0,a,i0)') 'matrix applications: ', info%matvecs, &
            ', preconditioner applications: ', info%preconditioner_applications
    flush(output_unit)
    call require_status(status, 'solve')
    residual = rhs-matmul(a,x)
    residual_norm = norm2(residual)/norm2(rhs)
    error_norm = norm2(x-exact)/norm2(exact)
    write(*,'(a,es12.4,a,es12.4)') 'true relative residual: ', residual_norm, &
        ', relative solution error: ', error_norm
    if (.not.ieee_is_finite(residual_norm) .or. &
        .not.ieee_is_finite(error_norm)) error stop 'Nonfinite solution metrics'
    if (residual_norm > tolerance) error stop 'True residual exceeds tolerance'
    write(*,'(a)') 'result: success'

contains

    ! --------------------------------------------------------------------------
    recursive subroutine geometric_order(x1, x2, y1, y2, z1, z2)
        !! Order subboxes before their one-node geometric separator plane.
        integer, intent(in) :: x1
            !! First node coordinate on x.
        integer, intent(in) :: x2
            !! Last node coordinate on x.
        integer, intent(in) :: y1
            !! First node coordinate on y.
        integer, intent(in) :: y2
            !! Last node coordinate on y.
        integer, intent(in) :: z1
            !! First node coordinate on z.
        integer, intent(in) :: z2
            !! Last node coordinate on z.
        integer :: mid, ix, iy, iz, component, v, longest
        if (x1 > x2 .or. y1 > y2 .or. z1 > z2) return
        longest = max(x2-x1, y2-y1, z2-z1)
        if (longest <= 1) then
            do iz = z1, z2
                do iy = y1, y2
                    do ix = x1, x2
                        v = node_index(ix,iy,iz)
                        do component = 1, 3
                            pos = pos+1
                            permutation(pos) = 3*(v-1)+component
                        end do
                    end do
                end do
            end do
        else if (x2-x1 == longest) then
            mid = (x1+x2)/2
            call geometric_order(x1,mid-1,y1,y2,z1,z2)
            call geometric_order(mid+1,x2,y1,y2,z1,z2)
            call geometric_order(mid,mid,y1,y2,z1,z2)
        else if (y2-y1 == longest) then
            mid = (y1+y2)/2
            call geometric_order(x1,x2,y1,mid-1,z1,z2)
            call geometric_order(x1,x2,mid+1,y2,z1,z2)
            call geometric_order(x1,x2,mid,mid,z1,z2)
        else
            mid = (z1+z2)/2
            call geometric_order(x1,x2,y1,y2,z1,mid-1)
            call geometric_order(x1,x2,y1,y2,mid+1,z2)
            call geometric_order(x1,x2,y1,y2,mid,mid)
        end if
    end subroutine

    ! --------------------------------------------------------------------------
    subroutine report_direct_info(info)
        !! Print symbolic fill and checked failure details, when available.
        type(sparse_direct_diagnostics), intent(in) :: info
            !! Snapshot returned by the direct solver.
        if (info%fill_available) then
            write(*,'(a,i0)') 'predicted factor entries: ', info%factor_entries
        end if
        if (info%storage_estimate_available) then
            write(*,'(a,i0)') 'factor index bytes: ', info%factor_index_bytes
            write(*,'(a,i0)') 'factor value bytes: ', info%factor_value_bytes
        else if (info%fill_available) then
            write(*,'(a)') 'factor payload estimate exceeds int64 capacity'
        end if
        if (len_trim(info%failure) > 0) &
            write(*,'(a,a)') 'Cholesky failure detail: ', trim(info%failure)
        flush(output_unit)
    end subroutine

    ! --------------------------------------------------------------------------
    pure function node_index(ix, iy, iz) result(index)
        !! Map one interior grid point to a one-based node number.
        integer, intent(in) :: ix
            !! Interior x index.
        integer, intent(in) :: iy
            !! Interior y index.
        integer, intent(in) :: iz
            !! Interior z index.
        integer :: index
            !! Node number.
        index = ix + grid*(iy-1) + grid*grid*(iz-1)
    end function

    ! --------------------------------------------------------------------------
    pure function valid_neighbor(ix, iy, iz, ox, oy, oz) result(valid)
        !! Test whether an offset node is inside the clamped boundary.
        integer, intent(in) :: ix
            !! Interior x index.
        integer, intent(in) :: iy
            !! Interior y index.
        integer, intent(in) :: iz
            !! Interior z index.
        integer, intent(in) :: ox
            !! Neighbor x offset.
        integer, intent(in) :: oy
            !! Neighbor y offset.
        integer, intent(in) :: oz
            !! Neighbor z offset.
        logical :: valid
            !! True for a retained interior neighbor.
        valid = ix+ox >= 1 .and. ix+ox <= grid .and. &
            iy+oy >= 1 .and. iy+oy <= grid .and. &
            iz+oz >= 1 .and. iz+oz <= grid
    end function

    ! --------------------------------------------------------------------------
    subroutine require_status(code, stage)
        !! Abort with the stage and status when a library operation fails.
        integer, intent(in) :: code
            !! Library status code.
        character(len=*), intent(in) :: stage
            !! Name of the operation.
        if (code /= LA_NO_ERROR) then
            write(*,'(a,a,a,i0)') trim(stage), ' failed; status: ', '', code
            flush(output_unit)
            error stop 'Benchmark operation failed'
        end if
    end subroutine

    ! --------------------------------------------------------------------------
    subroutine element_stencil(result)
        !! Assemble a unit Q1 hexahedron and its interior-node stencil.
        !! Checks symmetry, rigid translations, and uniform-strain energy.
        real(real64), intent(out) :: result(3,3,3,3,3)
            !! Coupling blocks indexed by displacement and neighbor offset.
        real(real64) :: element(8,8,3,3), gradient(3,8), x(3), &
            shape(2,3), deriv(2), lambda, mu, point, value, energy, scale, &
            symmetric(3,3,3,3,3)
        integer :: vertex(3,8), a1, b1, alpha, beta, qx, qy, qz, d, &
            ox, oy, oz

        vertex(:,1) = [0,0,0]
        vertex(:,2) = [1,0,0]
        vertex(:,3) = [0,1,0]
        vertex(:,4) = [1,1,0]
        vertex(:,5) = [0,0,1]
        vertex(:,6) = [1,0,1]
        vertex(:,7) = [0,1,1]
        vertex(:,8) = [1,1,1]
        lambda = young*poisson/((1.0d0+poisson)*(1.0d0-2.0d0*poisson))
        mu = young/(2.0d0*(1.0d0+poisson))
        point = 1.0d0/sqrt(3.0d0)
        deriv = [-1.0d0,1.0d0]
        element = 0.0d0
        do qz = 1, 2
            do qy = 1, 2
                do qx = 1, 2
                    x = 0.5d0*(1.0d0 + point * &
                        [real(2*qx-3,real64), real(2*qy-3,real64), &
                         real(2*qz-3,real64)])
                    do d = 1, 3
                        shape(:,d) = [1.0d0-x(d),x(d)]
                    end do
                    do a1 = 1, 8
                        do d = 1, 3
                            gradient(d,a1) = deriv(vertex(d,a1)+1)
                            do beta = 1, 3
                                if (beta /= d) gradient(d,a1) = &
                                    gradient(d,a1)*shape(vertex(beta,a1)+1,beta)
                            end do
                        end do
                    end do
                    do a1 = 1, 8
                        do b1 = 1, 8
                            do alpha = 1, 3
                                do beta = 1, 3
                                    value = lambda*gradient(alpha,a1) * &
                                        gradient(beta,b1) + &
                                        mu*gradient(beta,a1)*gradient(alpha,b1)
                                    if (alpha == beta) value = value + &
                                        mu*dot_product(gradient(:,a1), &
                                            gradient(:,b1))
                                    element(a1,b1,alpha,beta) = &
                                        element(a1,b1,alpha,beta) + value/8.0d0
                                end do
                            end do
                        end do
                    end do
                end do
            end do
        end do
        scale = maxval(abs(element))
        do a1 = 1, 8
            do alpha = 1, 3
                do beta = 1, 3
                    if (abs(sum(element(a1,:,alpha,beta))) > 1.0d-12*scale) &
                        error stop 'Element does not preserve translation'
                    do b1 = 1, 8
                        if (abs(element(a1,b1,alpha,beta) - &
                            element(b1,a1,beta,alpha)) > 1.0d-12*scale) &
                            error stop 'Element stiffness is not symmetric'
                    end do
                end do
            end do
        end do
        energy = 0.0d0
        do a1 = 1, 8
            do b1 = 1, 8
                energy = energy + real(vertex(1,a1)*vertex(1,b1),real64) * &
                    element(a1,b1,1,1)
            end do
        end do
        if (abs(energy-(lambda+2.0d0*mu)) > 1.0d-12*young) &
            error stop 'Element uniform-strain energy is incorrect'
        result = 0.0d0
        do a1 = 1, 8
            do b1 = 1, 8
                ox = vertex(1,b1)-vertex(1,a1)+2
                oy = vertex(2,b1)-vertex(2,a1)+2
                oz = vertex(3,b1)-vertex(3,a1)+2
                result(:,:,ox,oy,oz) = result(:,:,ox,oy,oz) + &
                    element(a1,b1,:,:)
            end do
        end do
        symmetric = result
        do oz = 1, 3
            do oy = 1, 3
                do ox = 1, 3
                    do alpha = 1, 3
                        do beta = 1, 3
                            result(alpha,beta,ox,oy,oz) = 0.5d0 * &
                                (symmetric(alpha,beta,ox,oy,oz) + &
                                symmetric(beta,alpha,4-ox,4-oy,4-oz))
                        end do
                    end do
                end do
            end do
        end do
        where (abs(result) < 1.0d-14*maxval(abs(result))) result = 0.0d0
    end subroutine
end program
