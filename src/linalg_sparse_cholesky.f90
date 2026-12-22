! linalg_sparse_cholesky.f90
! SPDX-License-Identifier: MIT
module linalg_sparse_cholesky
    !! Supernodal Cholesky factorization of sparse symmetric matrices.
    !!
    !! Neighboring factor columns with nearly the same structure are stored
    !! together as dense panels, so that numerical work is performed by BLAS
    !! and LAPACK on dense blocks instead of on individual entries. A panel
    !! with R rows and C columns is an R-by-C column-major array whose leading
    !! C-by-C block holds the diagonal block; the strict upper triangle of that
    !! block is not referenced.
    !!
    !! The factorization is left-looking: a panel is assembled from the matrix,
    !! updated by each earlier panel that reaches it, and then factored. Panels
    !! must be numbered in a postorder of the elimination tree, which
    !! CHOLESKY_POSTORDER provides, so that every subtree is contiguous.
    use iso_fortran_env, only : real64, int64
    use omp_lib, only : omp_get_thread_num
    use ieee_arithmetic, only : ieee_is_finite
    use blas, only : DGEMM, DGEMV, DSYRK, DTRSM, DTRSV
    use lapack, only : DPOTRF
    use linalg_blas_threads, only : limit_blas_threads, restore_blas_threads
    use linalg_errors, only : LA_NO_ERROR, LA_OUT_OF_MEMORY_ERROR, &
        LA_POSITIVE_DEFINITE_ERROR
    implicit none
    private
    public :: sparse_cholesky_factors
    public :: cholesky_postorder
    public :: cholesky_symbolic
    public :: cholesky_factor
    public :: cholesky_solve

    integer, parameter :: max_panel_columns = 128
        !! Wider supernodes are split so their panels can be updated in
        !! parallel and so that a source block stays in cache.
    integer, parameter :: small_update = 256
        !! Updates needing fewer multiplications bypass BLAS call overhead.
    integer, parameter :: narrow_panel = 8
        !! Triangular solves use direct loops for panels up to this width.
    real(real64), parameter :: parallel_minimum = 2.0d6
        !! Smallest factorization, in floating-point operations, that is worth
        !! starting a thread team for.
    integer, parameter :: groups_per_thread = 16
        !! Target number of scheduling units per thread.

! ------------------------------------------------------------------------------
type :: sparse_cholesky_factors
    !! Panel structure and values of a supernodal Cholesky factor.
    integer :: n = 0
        !! Matrix order.
    integer :: panels = 0
        !! Number of dense panels.
    integer(int64) :: entries = 0_int64
        !! Structural entries of the lower factor, without panel padding.
    integer(int64) :: storage = 0_int64
        !! Stored values, including panel padding.
    integer(int64) :: indices = 0_int64
        !! Default integers needed to describe the factor.
    real(real64) :: operations = 0.0d0
        !! Estimated floating-point operations of one factorization.
    integer, allocatable, dimension(:) :: first
        !! First column of each panel, followed by N+1.
    integer, allocatable, dimension(:) :: height
        !! Number of rows in each panel.
    integer(int64), allocatable, dimension(:) :: row_start
        !! First position of each panel in ROWS. The panels of a split
        !! supernode share one list.
    integer, allocatable, dimension(:) :: rows
        !! Increasing row numbers; a panel's own columns come first.
    integer(int64), allocatable, dimension(:) :: value_start
        !! First position of each panel in VALUES, followed by the end.
    real(real64), allocatable, dimension(:) :: values
        !! Dense panels in column-major order.
    integer(int64), allocatable, dimension(:) :: block_start
        !! First block of each panel, followed by the end.
    integer, allocatable, dimension(:) :: block_target
        !! Panel whose columns contain the rows of each block.
    integer, allocatable, dimension(:) :: block_row
        !! Offset within the source panel of the first row of each block.
    integer(int64), allocatable, dimension(:) :: update_start
        !! First incoming update of each panel, followed by the end.
    integer, allocatable, dimension(:) :: update_source
        !! Increasing source panels of the incoming updates.
    integer(int64), allocatable, dimension(:) :: update_block
        !! Block of the source panel that produces each incoming update.
    integer, allocatable, dimension(:) :: parent
        !! Parent of each panel in the panel elimination tree, or zero.
    real(real64), allocatable, dimension(:) :: work
        !! Operations needed to update and factor each panel.
    integer(int64) :: buffer = 0_int64
        !! Largest update that must be formed in temporary storage.
end type

contains
! ------------------------------------------------------------------------------
subroutine cholesky_postorder(row_ptr, columns, permutation, inverse, flag)
    !! Renumber an ordering by a postorder of its elimination tree. The factor
    !! keeps the same fill, but each subtree becomes a contiguous range.
    integer, intent(in), dimension(:) :: row_ptr
        !! CSR row pointers of a matrix with a symmetric pattern.
    integer, intent(in), dimension(:) :: columns
        !! CSR column indices.
    integer, intent(inout), dimension(:) :: permutation
        !! New-to-original ordering, updated in place.
    integer, intent(inout), dimension(:) :: inverse
        !! Original-to-new ordering, updated in place.
    integer, intent(out) :: flag
        !! LA_NO_ERROR or LA_OUT_OF_MEMORY_ERROR.
    integer, allocatable, dimension(:) :: parent, child, sibling, order
    integer :: n, i, node, count, stat

    n = size(permutation)
    flag = LA_OUT_OF_MEMORY_ERROR
    allocate(parent(n), child(n), sibling(n), order(n), stat=stat)
    if (stat /= 0) return
    call elimination_tree(row_ptr, columns, parent, flag, permutation, inverse)
    if (flag /= LA_NO_ERROR) return
    child = 0
    sibling = 0
    do i = n, 1, -1
        if (parent(i) == 0) cycle
        sibling(i) = child(parent(i))
        child(parent(i)) = i
    end do
    count = 0
    do i = 1, n
        if (parent(i) /= 0) cycle
        node = i
        do
            do while (child(node) /= 0)
                node = child(node)
            end do
            ! Number this leaf, then climb past every node whose last child
            ! has just been numbered.
            do
                count = count+1
                order(count) = permutation(node)
                if (node == i) exit
                if (sibling(node) /= 0) exit
                node = parent(node)
            end do
            if (node == i) exit
            node = sibling(node)
        end do
    end do
    permutation = order
    do i = 1, n
        inverse(permutation(i)) = i
    end do
    flag = LA_NO_ERROR
end subroutine

! ------------------------------------------------------------------------------
subroutine elimination_tree(row_ptr, columns, parent, flag, permutation, &
    inverse)
    !! Construct the elimination tree of a symmetric pattern, optionally after
    !! a symmetric permutation.
    integer, intent(in), dimension(:) :: row_ptr
        !! CSR row pointers.
    integer, intent(in), dimension(:) :: columns
        !! CSR column indices.
    integer, intent(out), dimension(:) :: parent
        !! Parent of each column, or zero for a root.
    integer, intent(out) :: flag
        !! LA_NO_ERROR or LA_OUT_OF_MEMORY_ERROR.
    integer, intent(in), dimension(:), optional :: permutation
        !! New-to-original ordering; requires INVERSE.
    integer, intent(in), dimension(:), optional :: inverse
        !! Original-to-new ordering; requires PERMUTATION.
    integer, allocatable, dimension(:) :: ancestor
    integer :: k, row, p, i, previous, stat

    flag = LA_OUT_OF_MEMORY_ERROR
    allocate(ancestor(size(parent)), stat=stat)
    if (stat /= 0) return
    parent = 0
    ancestor = 0
    do k = 1, size(parent)
        row = k
        if (present(permutation)) row = permutation(k)
        do p = row_ptr(row), row_ptr(row+1)-1
            i = columns(p)
            if (present(inverse)) i = inverse(i)
            ! Compress the path to the current root while following it.
            do while (i > 0 .and. i < k)
                previous = ancestor(i)
                ancestor(i) = k
                if (previous == 0) parent(i) = k
                i = previous
            end do
        end do
    end do
    flag = LA_NO_ERROR
end subroutine

! ------------------------------------------------------------------------------
subroutine column_counts(row_ptr, columns, parent, counts, flag)
    !! Count the entries of each factor column without forming the fill, using
    !! the row-subtree method of Gilbert, Ng, and Peyton.
    integer, intent(in), dimension(:) :: row_ptr
        !! CSR row pointers of a postordered symmetric pattern.
    integer, intent(in), dimension(:) :: columns
        !! CSR column indices.
    integer, intent(in), dimension(:) :: parent
        !! Postordered elimination tree.
    integer, intent(out), dimension(:) :: counts
        !! Entries of each column, including the diagonal.
    integer, intent(out) :: flag
        !! LA_NO_ERROR or LA_OUT_OF_MEMORY_ERROR.
    integer, allocatable, dimension(:) :: first, newest, leaf, ancestor
    integer :: n, i, j, p, node, root, next, stat

    n = size(parent)
    flag = LA_OUT_OF_MEMORY_ERROR
    allocate(first(n), newest(n), leaf(n), ancestor(n), stat=stat)
    if (stat /= 0) return
    first = 0
    counts = 0
    do j = 1, n
        ancestor(j) = j
        if (first(j) == 0) then
            first(j) = j
            counts(j) = 1
        end if
        if (parent(j) == 0) cycle
        if (first(parent(j)) == 0) first(parent(j)) = first(j)
    end do
    newest = 0
    leaf = 0
    ! COUNTS first holds differences whose subtree sums are the column counts.
    ! Each leaf of a row's subtree adds one path to the root; the part shared
    ! with the previous leaf's path begins at their common ancestor.
    do j = 1, n
        if (parent(j) > 0) counts(parent(j)) = counts(parent(j))-1
        do p = row_ptr(j), row_ptr(j+1)-1
            i = columns(p)
            if (i <= j) cycle
            if (first(j) <= newest(i)) cycle
            newest(i) = first(j)
            counts(j) = counts(j)+1
            if (leaf(i) > 0) then
                root = leaf(i)
                do while (ancestor(root) /= root)
                    root = ancestor(root)
                end do
                node = leaf(i)
                do while (node /= root)
                    next = ancestor(node)
                    ancestor(node) = root
                    node = next
                end do
                counts(root) = counts(root)-1
            end if
            leaf(i) = j
        end do
        if (parent(j) > 0) ancestor(j) = parent(j)
    end do
    do j = 1, n
        if (parent(j) > 0) counts(parent(j)) = counts(parent(j))+counts(j)
    end do
    flag = LA_NO_ERROR
end subroutine

! ------------------------------------------------------------------------------
subroutine cholesky_symbolic(row_ptr, columns, factors, flag, failure)
    !! Build the panel structure of the factor of a postordered matrix.
    integer, intent(in), dimension(:) :: row_ptr
        !! CSR row pointers of a postordered symmetric pattern.
    integer, intent(in), dimension(:) :: columns
        !! CSR column indices.
    type(sparse_cholesky_factors), intent(out) :: factors
        !! Symbolic factor without values. ENTRIES is set as soon as it is
        !! known, even if a later allocation fails.
    integer, intent(out) :: flag
        !! LA_NO_ERROR or LA_OUT_OF_MEMORY_ERROR.
    character(len=*), intent(inout) :: failure
        !! Description of the failure, unchanged on success.
    integer, allocatable, dimension(:) :: tree, counts, super
    integer :: n, supers, stat

    n = size(row_ptr)-1
    factors%n = n
    flag = LA_OUT_OF_MEMORY_ERROR
    allocate(tree(n), counts(n), super(n+1), stat=stat)
    if (stat == 0) call elimination_tree(row_ptr, columns, tree, flag)
    if (flag == LA_NO_ERROR) &
        call column_counts(row_ptr, columns, tree, counts, flag)
    if (flag == LA_NO_ERROR) then
        factors%entries = sum(int(counts,int64))
        call find_supernodes(tree, counts, super, supers, flag)
    end if
    if (flag /= LA_NO_ERROR) then
        failure = 'symbolic workspace allocation'
        return
    end if
    call build_panels(super(:supers+1), counts, factors, flag)
    if (flag == LA_NO_ERROR) &
        call panel_rows(row_ptr, columns, tree, super(:supers+1), factors, flag)
    if (flag == LA_NO_ERROR) call panel_updates(factors, flag)
    if (flag /= LA_NO_ERROR) failure = 'factor structure allocation'
end subroutine

! ------------------------------------------------------------------------------
subroutine find_supernodes(tree, counts, super, supers, flag)
    !! Group consecutive columns into supernodes. Columns with identical
    !! structure are joined first; a child is then merged with its parent when
    !! the larger dense block is worth the explicit zeros it stores.
    integer, intent(in), dimension(:) :: tree
        !! Postordered elimination tree.
    integer, intent(in), dimension(:) :: counts
        !! Entries of each factor column.
    integer, intent(out), dimension(:) :: super
        !! First column of each supernode, followed by N+1.
    integer, intent(out) :: supers
        !! Number of supernodes.
    integer, intent(out) :: flag
        !! LA_NO_ERROR or LA_OUT_OF_MEMORY_ERROR.
    integer :: n, j, last, start, width, stat
    integer(int64) :: filled, stored
    integer(int64), allocatable, dimension(:) :: total
    real(real64) :: zeros, allowed

    n = size(tree)
    supers = 0
    flag = LA_OUT_OF_MEMORY_ERROR
    allocate(total(0:n), stat=stat)
    if (stat /= 0) return
    total(0) = 0_int64
    do j = 1, n
        total(j) = total(j-1)+int(counts(j),int64)
    end do
    j = 1
    do while (j <= n)
        last = j
        do while (last < n)
            if (tree(last) /= last+1) exit
            if (counts(last) /= counts(last+1)+1) exit
            last = last+1
        end do
        supers = supers+1
        super(supers) = j
        ! SUPER acts as a stack: the preceding supernode ends just before this
        ! one and is mergeable only if its parent lies in this one.
        do while (supers > 1)
            start = super(supers)
            if (tree(start-1) < start .or. tree(start-1) > last) exit
            width = last-super(supers-1)+1
            stored = int(width,int64)*(int(width,int64)+1_int64)/2_int64 + &
                int(width,int64)*int(counts(last)-1,int64)
            filled = total(last)-total(super(supers-1)-1)
            zeros = real(stored-filled,real64)/real(stored,real64)
            allowed = 0.05d0
            if (width <= 48) allowed = 0.15d0
            if (width <= 16) allowed = 0.5d0
            if (width <= 4) allowed = 1.0d0
            if (zeros > allowed) exit
            supers = supers-1
        end do
        j = last+1
    end do
    super(supers+1) = n+1
    flag = LA_NO_ERROR
end subroutine

! ------------------------------------------------------------------------------
subroutine build_panels(super, counts, factors, flag)
    !! Split supernodes into panels and lay out their indices and values.
    integer, intent(in), dimension(:) :: super
        !! First column of each supernode, followed by N+1.
    integer, intent(in), dimension(:) :: counts
        !! Entries of each factor column.
    type(sparse_cholesky_factors), intent(inout) :: factors
        !! Factor that receives the panel layout.
    integer, intent(out) :: flag
        !! LA_NO_ERROR or LA_OUT_OF_MEMORY_ERROR.
    integer :: s, supers, panel, part, parts, width, height, start, finish
    integer :: stat
    integer(int64) :: rows

    supers = size(super)-1
    factors%panels = 0
    do s = 1, supers
        width = super(s+1)-super(s)
        factors%panels = factors%panels+(width-1)/max_panel_columns+1
    end do
    flag = LA_OUT_OF_MEMORY_ERROR
    allocate(factors%first(factors%panels+1), factors%height(factors%panels), &
        factors%row_start(factors%panels), &
        factors%value_start(factors%panels+1), stat=stat)
    if (stat /= 0) return
    panel = 0
    rows = 1_int64
    factors%value_start(1) = 1_int64
    do s = 1, supers
        width = super(s+1)-super(s)
        height = width+counts(super(s+1)-1)-1
        parts = (width-1)/max_panel_columns+1
        start = 0
        do part = 1, parts
            panel = panel+1
            finish = int(int(width,int64)*part/parts)
            factors%first(panel) = super(s)+start
            factors%height(panel) = height-start
            factors%row_start(panel) = rows+start
            factors%value_start(panel+1) = factors%value_start(panel) + &
                int(height-start,int64)*int(finish-start,int64)
            start = finish
        end do
        rows = rows+height
    end do
    factors%first(panel+1) = factors%n+1
    factors%storage = factors%value_start(panel+1)-1_int64
    allocate(factors%rows(rows-1_int64), stat=stat)
    if (stat == 0) flag = LA_NO_ERROR
end subroutine

! ------------------------------------------------------------------------------
subroutine panel_rows(row_ptr, columns, tree, super, factors, flag)
    !! Determine the increasing row list of every supernode as the union of its
    !! matrix rows and the rows passed up by its children.
    integer, intent(in), dimension(:) :: row_ptr
        !! CSR row pointers.
    integer, intent(in), dimension(:) :: columns
        !! CSR column indices.
    integer, intent(in), dimension(:) :: tree
        !! Postordered elimination tree.
    integer, intent(in), dimension(:) :: super
        !! First column of each supernode, followed by N+1.
    type(sparse_cholesky_factors), intent(inout) :: factors
        !! Factor whose row lists are filled.
    integer, intent(out) :: flag
        !! LA_NO_ERROR or LA_OUT_OF_MEMORY_ERROR.
    integer, allocatable, dimension(:) :: mark, owner, child, sibling
    integer(int64), allocatable, dimension(:) :: start
    integer :: supers, s, c, j, p, row, last, stat
    integer(int64) :: q, r, below

    supers = size(super)-1
    flag = LA_OUT_OF_MEMORY_ERROR
    allocate(mark(factors%n), owner(factors%n), child(supers), &
        sibling(supers), start(supers+1), stat=stat)
    if (stat /= 0) return
    mark = 0
    child = 0
    sibling = 0
    s = 1
    do p = 1, factors%panels
        if (factors%first(p) /= super(s)) cycle
        start(s) = factors%row_start(p)
        s = s+1
    end do
    start(supers+1) = size(factors%rows,kind=int64)+1_int64
    do s = 1, supers
        owner(super(s):super(s+1)-1) = s
    end do
    do s = 1, supers
        last = super(s+1)-1
        q = start(s)
        do j = super(s), last
            factors%rows(q) = j
            q = q+1_int64
        end do
        below = q
        do j = super(s), last
            do p = row_ptr(j), row_ptr(j+1)-1
                row = columns(p)
                if (row <= last) cycle
                if (mark(row) == s) cycle
                mark(row) = s
                factors%rows(q) = row
                q = q+1_int64
            end do
        end do
        c = child(s)
        do while (c > 0)
            do r = start(c)+(super(c+1)-super(c)), start(c+1)-1_int64
                row = factors%rows(r)
                if (row <= last) cycle
                if (mark(row) == s) cycle
                mark(row) = s
                factors%rows(q) = row
                q = q+1_int64
            end do
            c = sibling(c)
        end do
        call sort_integers(factors%rows(below:q-1_int64))
        if (tree(last) == 0) cycle
        c = owner(tree(last))
        sibling(s) = child(c)
        child(c) = s
    end do
    flag = LA_NO_ERROR
end subroutine

! ------------------------------------------------------------------------------
subroutine panel_updates(factors, flag)
    !! Find the blocks through which each panel updates later panels, the
    !! reverse lists used by the left-looking factorization, and the work.
    type(sparse_cholesky_factors), intent(inout) :: factors
        !! Factor with panels and row lists.
    integer, intent(out) :: flag
        !! LA_NO_ERROR or LA_OUT_OF_MEMORY_ERROR.
    integer, allocatable, dimension(:) :: owner
    integer(int64), allocatable, dimension(:) :: next
    integer(int64) :: q, count
    integer :: panel, target, width, height, i, m, k, pass, stat

    flag = LA_OUT_OF_MEMORY_ERROR
    allocate(owner(factors%n), next(factors%panels), &
        factors%block_start(factors%panels+1), &
        factors%update_start(factors%panels+1), &
        factors%parent(factors%panels), factors%work(factors%panels), &
        stat=stat)
    if (stat /= 0) return
    do panel = 1, factors%panels
        owner(factors%first(panel):factors%first(panel+1)-1) = panel
    end do
    factors%parent = 0
    ! Count the blocks, allocate their lists, and then fill them.
    do pass = 1, 2
        count = 0_int64
        do panel = 1, factors%panels
            factors%block_start(panel) = count+1_int64
            target = 0
            do i = factors%first(panel+1)-factors%first(panel)+1, &
                factors%height(panel)
                k = owner(factors%rows(factors%row_start(panel)+i-1))
                if (k == target) cycle
                if (target == 0) factors%parent(panel) = k
                target = k
                count = count+1_int64
                if (pass == 1) cycle
                factors%block_target(count) = k
                factors%block_row(count) = i
            end do
        end do
        factors%block_start(factors%panels+1) = count+1_int64
        if (pass == 2) exit
        allocate(factors%block_target(count), factors%block_row(count), &
            factors%update_source(count), factors%update_block(count), &
            stat=stat)
        if (stat /= 0) return
    end do
    next = 0_int64
    do q = 1_int64, count
        next(factors%block_target(q)) = next(factors%block_target(q))+1_int64
    end do
    factors%update_start(1) = 1_int64
    do panel = 1, factors%panels
        factors%update_start(panel+1) = factors%update_start(panel)+next(panel)
        width = factors%first(panel+1)-factors%first(panel)
        height = factors%height(panel)-width
        ! The constants represent the overhead of visiting a panel or block.
        factors%work(panel) = real(width,real64)**2* &
            (real(width,real64)/3.0d0+real(height,real64))+100.0d0
    end do
    next = factors%update_start(:factors%panels)
    factors%buffer = 1_int64
    do panel = 1, factors%panels
        width = factors%first(panel+1)-factors%first(panel)
        do q = factors%block_start(panel), factors%block_start(panel+1)-1_int64
            target = factors%block_target(q)
            factors%update_source(next(target)) = panel
            factors%update_block(next(target)) = q
            next(target) = next(target)+1_int64
            m = factors%height(panel)-factors%block_row(q)+1
            k = block_rows(factors, panel, q)
            factors%work(target) = factors%work(target) + real(width,real64)* &
                real(k,real64)*(2.0d0*real(m,real64)-real(k,real64))+100.0d0
            factors%buffer = max(factors%buffer, int(m,int64)*int(k,int64))
        end do
    end do
    factors%operations = sum(factors%work)
    ! Each panel has eight 64-bit and default indices, and each block five.
    factors%indices = size(factors%rows,kind=int64)+5_int64*count + &
        14_int64*int(factors%panels,int64)
    flag = LA_NO_ERROR
end subroutine

! ------------------------------------------------------------------------------
pure integer function block_rows(factors, panel, block) result(rows)
    !! Number of rows in one block of a panel.
    type(sparse_cholesky_factors), intent(in) :: factors
        !! Symbolic factor.
    integer, intent(in) :: panel
        !! Panel containing the block.
    integer(int64), intent(in) :: block
        !! Block number.
    if (block+1_int64 < factors%block_start(panel+1)) then
        rows = factors%block_row(block+1)-factors%block_row(block)
    else
        rows = factors%height(panel)-factors%block_row(block)+1
    end if
end function

! ------------------------------------------------------------------------------
subroutine cholesky_factor(row_ptr, columns, values, factors, threads, &
    parallel, flag, failure)
    !! Factor a postordered matrix. Independent groups of panels are factored
    !! in parallel, and updates of large panels are applied in parallel. Tasks
    !! that modify a group run in a fixed order, so the order of the arithmetic
    !! does not depend on the number of threads.
    integer, intent(in), dimension(:) :: row_ptr
        !! CSR row pointers used for the symbolic factorization.
    integer, intent(in), dimension(:) :: columns
        !! CSR column indices.
    real(real64), intent(in), dimension(:) :: values
        !! CSR values of a symmetric matrix.
    type(sparse_cholesky_factors), intent(inout) :: factors
        !! Symbolic factor whose values are computed.
    integer, intent(in) :: threads
        !! Largest number of threads to use.
    logical, intent(out) :: parallel
        !! Whether a thread team was requested.
    integer, intent(out) :: flag
        !! LA_NO_ERROR, LA_POSITIVE_DEFINITE_ERROR, or LA_OUT_OF_MEMORY_ERROR.
    character(len=*), intent(inout) :: failure
        !! Description of an allocation failure, otherwise unchanged.
    integer, allocatable, dimension(:) :: group, owner, mark, sources
    integer, allocatable, dimension(:,:) :: map
    real(real64), allocatable, dimension(:,:) :: buffer
    integer :: groups, g, h, i, k, count, team, stat, failed, status, tid
    integer :: blas_threads
    integer(int64) :: q

    parallel = .false.
    flag = LA_OUT_OF_MEMORY_ERROR
    if (.not.allocated(factors%values)) then
        allocate(factors%values(factors%storage), stat=stat)
        if (stat /= 0) then
            failure = 'factor value allocation'
            return
        end if
    end if
    failure = 'factor workspace allocation'
    team = threads
    groups = 1
    if (factors%operations < parallel_minimum) team = 1
    if (team > 1) then
        allocate(group(factors%panels+1), stat=stat)
        if (stat /= 0) return
        call group_panels(factors, team, group, groups, flag)
        if (flag /= LA_NO_ERROR) return
        flag = LA_OUT_OF_MEMORY_ERROR
        if (groups < 2) team = 1
    end if
    allocate(map(factors%n,team), buffer(factors%buffer,team), stat=stat)
    if (stat /= 0) return
    if (team == 1) then
        failure = ''
        call factor_group(row_ptr, columns, values, factors, 1, &
            factors%panels, .true., map(:,1), buffer(:,1), flag)
        return
    end if
    allocate(owner(factors%panels), mark(groups), sources(groups), stat=stat)
    if (stat /= 0) return
    failure = ''
    parallel = .true.
    do g = 1, groups
        owner(group(g):group(g+1)-1) = g
    end do
    mark = 0
    failed = 0
    ! GROUP(G) stands for all values of group G in the dependencies. Tasks that
    ! write a group run in creation order, and a task that reads a group waits
    ! until that group has been factored. The tasks provide the parallelism, so
    ! BLAS must not start further threads from within them.
    !$omp parallel default(shared) num_threads(team) private(blas_threads)
    blas_threads = limit_blas_threads()
    !$omp single private(g,h,i,k,count,q)
    do g = 1, groups
        count = 0
        do k = group(g), group(g+1)-1
            do q = factors%update_start(k), factors%update_start(k+1)-1_int64
                h = owner(factors%update_source(q))
                if (h == g) exit
                if (mark(h) == g) cycle
                mark(h) = g
                count = count+1
                sources(count) = h
            end do
        end do
        call sort_integers(sources(:count))
        if (count > 0) then
            !$omp task default(shared) firstprivate(g) private(k,tid) &
            !$omp depend(inout:group(g))
            tid = omp_get_thread_num()+1
            do k = group(g), group(g+1)-1
                call assemble_panel(row_ptr, columns, values, factors, k, &
                    map(:,tid))
            end do
            !$omp end task
        end if
        do i = 1, count
            h = sources(i)
            !$omp task default(shared) firstprivate(g,h) &
            !$omp private(k,status,tid) &
            !$omp depend(in:group(h)) depend(inout:group(g))
            tid = omp_get_thread_num()+1
            !$omp atomic read
            status = failed
            if (status == 0) then
                do k = group(g), group(g+1)-1
                    call update_panel(factors, k, group(h), group(h+1)-1, &
                        map(:,tid), buffer(:,tid))
                end do
            end if
            !$omp end task
        end do
        !$omp task default(shared) firstprivate(g,count) &
        !$omp private(status,tid) depend(inout:group(g))
        tid = omp_get_thread_num()+1
        !$omp atomic read
        status = failed
        if (status == 0) then
            call factor_group(row_ptr, columns, values, factors, group(g), &
                group(g+1)-1, count == 0, map(:,tid), buffer(:,tid), status)
            if (status /= LA_NO_ERROR) then
                !$omp atomic write
                failed = 1
            end if
        end if
        !$omp end task
    end do
    !$omp end single
    call restore_blas_threads(blas_threads)
    !$omp end parallel
    flag = LA_NO_ERROR
    if (failed /= 0) flag = LA_POSITIVE_DEFINITE_ERROR
end subroutine

! ------------------------------------------------------------------------------
subroutine group_panels(factors, threads, group, groups, flag)
    !! Divide the panels into contiguous scheduling units. Subtrees that are
    !! small compared with one thread's share are kept whole; the remaining
    !! panels stay separate unless they are too small to be worth a task.
    type(sparse_cholesky_factors), intent(in) :: factors
        !! Symbolic factor.
    integer, intent(in) :: threads
        !! Size of the thread team.
    integer, intent(out), dimension(:) :: group
        !! First panel of each group, followed by the end.
    integer, intent(out) :: groups
        !! Number of groups.
    integer, intent(out) :: flag
        !! LA_NO_ERROR or LA_OUT_OF_MEMORY_ERROR.
    real(real64), allocatable, dimension(:) :: subtree
    integer, allocatable, dimension(:) :: first
    integer :: panel, root, stat
    real(real64) :: large, limit, current, added
    logical :: upper, previous

    flag = LA_OUT_OF_MEMORY_ERROR
    groups = 0
    allocate(subtree(factors%panels), first(factors%panels), stat=stat)
    if (stat /= 0) return
    do panel = 1, factors%panels
        subtree(panel) = factors%work(panel)
        first(panel) = panel
    end do
    do panel = 1, factors%panels
        root = factors%parent(panel)
        if (root == 0) cycle
        subtree(root) = subtree(root)+subtree(panel)
        first(root) = min(first(root), first(panel))
    end do
    large = factors%operations/real(groups_per_thread*threads,real64)
    current = 0.0d0
    previous = .false.
    panel = 1
    do while (panel <= factors%panels)
        ! Find the largest acceptable subtree that starts at this panel.
        root = panel
        do while (factors%parent(root) > 0)
            if (first(factors%parent(root)) /= panel) exit
            if (subtree(factors%parent(root)) > large) exit
            root = factors%parent(root)
        end do
        upper = first(root) < panel .or. subtree(root) > large
        added = subtree(root)
        limit = large
        if (upper) then
            added = factors%work(root)
            limit = large/8.0d0
        end if
        if (groups == 0 .or. (upper .neqv. previous) .or. &
            current+added > limit) then
            groups = groups+1
            group(groups) = panel
            current = 0.0d0
        end if
        current = current+added
        previous = upper
        panel = root+1
    end do
    group(groups+1) = factors%panels+1
    flag = LA_NO_ERROR
end subroutine

! ------------------------------------------------------------------------------
subroutine factor_group(row_ptr, columns, values, factors, first, last, &
    assemble, map, buffer, flag)
    !! Complete a contiguous group of panels whose external updates have been
    !! applied.
    integer, intent(in), dimension(:) :: row_ptr
        !! CSR row pointers.
    integer, intent(in), dimension(:) :: columns
        !! CSR column indices.
    real(real64), intent(in), dimension(:) :: values
        !! CSR values.
    type(sparse_cholesky_factors), intent(inout) :: factors
        !! Factor to update.
    integer, intent(in) :: first
        !! First panel of the group.
    integer, intent(in) :: last
        !! Last panel of the group.
    logical, intent(in) :: assemble
        !! Whether the panels must first be loaded from the matrix.
    integer, intent(inout), dimension(:) :: map
        !! Row-position workspace of matrix order.
    real(real64), intent(inout), contiguous, dimension(:) :: buffer
        !! Workspace for one update.
    integer, intent(out) :: flag
        !! LA_NO_ERROR or LA_POSITIVE_DEFINITE_ERROR.
    integer :: panel, width, height, info
    integer(int64) :: start, j

    flag = LA_POSITIVE_DEFINITE_ERROR
    do panel = first, last
        if (assemble) call assemble_panel(row_ptr, columns, values, factors, &
            panel, map)
        call update_panel(factors, panel, first, panel-1, map, buffer)
        width = factors%first(panel+1)-factors%first(panel)
        height = factors%height(panel)
        start = factors%value_start(panel)
        if (width == 1) then
            if (.not.ieee_is_finite(factors%values(start)) .or. &
                factors%values(start) <= 0.0d0) return
            factors%values(start) = sqrt(factors%values(start))
            do j = start+1_int64, start+height-1_int64
                factors%values(j) = factors%values(j)/factors%values(start)
            end do
            cycle
        end if
        call DPOTRF('L', width, factors%values(start), height, info)
        if (info /= 0) return
        ! Not every LAPACK implementation rejects nonfinite pivots.
        do j = start, factors%value_start(panel+1)-1_int64, height+1_int64
            if (.not.ieee_is_finite(factors%values(j)) .or. &
                factors%values(j) <= 0.0d0) return
        end do
        if (height > width) call DTRSM('R', 'L', 'T', 'N', height-width, &
            width, 1.0d0, factors%values(start), height, &
            factors%values(start+width), height)
    end do
    flag = LA_NO_ERROR
end subroutine

! ------------------------------------------------------------------------------
subroutine assemble_panel(row_ptr, columns, values, factors, panel, map)
    !! Load the matrix entries of a panel into zeroed storage.
    integer, intent(in), dimension(:) :: row_ptr
        !! CSR row pointers.
    integer, intent(in), dimension(:) :: columns
        !! CSR column indices.
    real(real64), intent(in), dimension(:) :: values
        !! CSR values.
    type(sparse_cholesky_factors), intent(inout) :: factors
        !! Factor to update.
    integer, intent(in) :: panel
        !! Panel to load.
    integer, intent(inout), dimension(:) :: map
        !! Row-position workspace of matrix order.
    integer :: i, j, p
    integer(int64) :: offset

    factors%values(factors%value_start(panel): &
        factors%value_start(panel+1)-1_int64) = 0.0d0
    do i = 1, factors%height(panel)
        map(factors%rows(factors%row_start(panel)+i-1)) = i
    end do
    offset = factors%value_start(panel)-1_int64
    do j = factors%first(panel), factors%first(panel+1)-1
        do p = row_ptr(j), row_ptr(j+1)-1
            if (columns(p) < j) cycle
            factors%values(offset+map(columns(p))) = values(p)
        end do
        offset = offset+factors%height(panel)
    end do
end subroutine

! ------------------------------------------------------------------------------
subroutine update_panel(factors, panel, first, last, map, buffer)
    !! Subtract the contributions of a range of earlier panels.
    type(sparse_cholesky_factors), intent(inout) :: factors
        !! Factor to update.
    integer, intent(in) :: panel
        !! Panel to modify.
    integer, intent(in) :: first
        !! First source panel to apply.
    integer, intent(in) :: last
        !! Last source panel to apply.
    integer, intent(inout), dimension(:) :: map
        !! Row-position workspace of matrix order.
    real(real64), intent(inout), contiguous, dimension(:) :: buffer
        !! Workspace for one update.
    integer :: i, j, k, source, width, m, columns, height, row, column
    integer(int64) :: low, high, middle, q, block, a, c, r, offset
    real(real64) :: factor

    low = factors%update_start(panel)
    high = factors%update_start(panel+1)
    do while (low < high)
        middle = (low+high)/2_int64
        if (factors%update_source(middle) < first) then
            low = middle+1_int64
        else
            high = middle
        end if
    end do
    if (low >= factors%update_start(panel+1)) return
    if (factors%update_source(low) > last) return
    height = factors%height(panel)
    do i = 1, height
        map(factors%rows(factors%row_start(panel)+i-1)) = i
    end do
    do q = low, factors%update_start(panel+1)-1_int64
        source = factors%update_source(q)
        if (source > last) exit
        ! The update is the lower trapezoid of the product of the source rows
        ! from ROW onward with the COLUMNS source rows that lie in this panel.
        block = factors%update_block(q)
        row = factors%block_row(block)
        width = factors%first(source+1)-factors%first(source)
        k = factors%height(source)
        m = k-row+1
        columns = block_rows(factors, source, block)
        a = factors%value_start(source)+row-1
        r = factors%row_start(source)+row-2
        i = map(factors%rows(r+1))
        if (map(factors%rows(r+m)) == i+m-1) then
            ! The rows are consecutive in this panel, so update it in place.
            c = factors%value_start(panel)+(i-1)*(int(height,int64)+1_int64)
            call DSYRK('L', 'N', columns, width, -1.0d0, factors%values(a), &
                k, 1.0d0, factors%values(c), height)
            if (m > columns) call DGEMM('N', 'T', m-columns, columns, width, &
                -1.0d0, factors%values(a+columns), k, factors%values(a), k, &
                1.0d0, factors%values(c+columns), height)
        else if (int(m,int64)*columns*width <= small_update) then
            do column = 1, columns
                offset = factors%value_start(panel)-1_int64 + &
                    int(map(factors%rows(r+column))-1,int64)*height
                do j = 0, width-1
                    c = a-1_int64+int(j,int64)*k
                    factor = factors%values(c+column)
                    do i = column, m
                        factors%values(offset+map(factors%rows(r+i))) = &
                            factors%values(offset+map(factors%rows(r+i))) - &
                            factors%values(c+i)*factor
                    end do
                end do
            end do
        else
            call DSYRK('L', 'N', columns, width, 1.0d0, factors%values(a), k, &
                0.0d0, buffer, m)
            if (m > columns) call DGEMM('N', 'T', m-columns, columns, width, &
                1.0d0, factors%values(a+columns), k, factors%values(a), k, &
                0.0d0, buffer(columns+1:), m)
            do column = 1, columns
                offset = factors%value_start(panel)-1_int64 + &
                    int(map(factors%rows(r+column))-1,int64)*height
                c = int(column-1,int64)*m
                do i = column, m
                    factors%values(offset+map(factors%rows(r+i))) = &
                        factors%values(offset+map(factors%rows(r+i))) - &
                        buffer(c+i)
                end do
            end do
        end if
    end do
end subroutine

! ------------------------------------------------------------------------------
subroutine cholesky_solve(factors, x, flag)
    !! Solve with the factor and its transpose, overwriting the right-hand side.
    type(sparse_cholesky_factors), intent(in) :: factors
        !! Numerical factor; not modified.
    real(real64), intent(inout), contiguous, dimension(:) :: x
        !! Right-hand side on input and solution on output.
    integer, intent(out) :: flag
        !! LA_NO_ERROR or LA_OUT_OF_MEMORY_ERROR.
    real(real64), allocatable, dimension(:) :: work
    integer :: panel, first, width, below, height, i, j, stat
    integer(int64) :: a, r
    real(real64) :: value

    flag = LA_OUT_OF_MEMORY_ERROR
    allocate(work(maxval(factors%height)), stat=stat)
    if (stat /= 0) return
    do panel = 1, factors%panels
        first = factors%first(panel)
        width = factors%first(panel+1)-first
        height = factors%height(panel)
        below = height-width
        a = factors%value_start(panel)
        r = factors%row_start(panel)+width-1
        if (width <= narrow_panel) then
            do j = 1, width
                value = x(first+j-1)/factors%values(a+j-1)
                x(first+j-1) = value
                do i = j+1, width
                    x(first+i-1) = x(first+i-1)-factors%values(a+i-1)*value
                end do
                do i = 1, below
                    x(factors%rows(r+i)) = x(factors%rows(r+i)) - &
                        factors%values(a+width-1+i)*value
                end do
                a = a+height
            end do
            cycle
        end if
        call DTRSV('L', 'N', 'N', width, factors%values(a), height, &
            x(first:), 1)
        if (below == 0) cycle
        call DGEMV('N', below, width, 1.0d0, factors%values(a+width), height, &
            x(first:), 1, 0.0d0, work, 1)
        do i = 1, below
            x(factors%rows(r+i)) = x(factors%rows(r+i))-work(i)
        end do
    end do
    do panel = factors%panels, 1, -1
        first = factors%first(panel)
        width = factors%first(panel+1)-first
        height = factors%height(panel)
        below = height-width
        a = factors%value_start(panel)
        r = factors%row_start(panel)+width-1
        if (width <= narrow_panel) then
            a = factors%value_start(panel+1)
            do j = width, 1, -1
                a = a-height
                value = x(first+j-1)
                do i = j+1, width
                    value = value-factors%values(a+i-1)*x(first+i-1)
                end do
                do i = 1, below
                    value = value-factors%values(a+width-1+i)* &
                        x(factors%rows(r+i))
                end do
                x(first+j-1) = value/factors%values(a+j-1)
            end do
            cycle
        end if
        if (below > 0) then
            do i = 1, below
                work(i) = x(factors%rows(r+i))
            end do
            call DGEMV('T', below, width, -1.0d0, factors%values(a+width), &
                height, work, 1, 1.0d0, x(first:), 1)
        end if
        call DTRSV('L', 'T', 'N', width, factors%values(a), height, &
            x(first:), 1)
    end do
    flag = LA_NO_ERROR
end subroutine

! ------------------------------------------------------------------------------
pure recursive subroutine sort_integers(x)
    !! Sort integers in increasing order.
    integer, intent(inout), dimension(:) :: x
        !! Values to sort in place.
    integer :: i, j, low, high, middle, value, pivot

    low = 1
    high = size(x)
    ! Recur into the smaller part only, which bounds the recursion depth.
    do while (high-low > 16)
        middle = low+(high-low)/2
        pivot = max(min(x(low),x(middle)), min(max(x(low),x(middle)),x(high)))
        i = low
        j = high
        do while (i <= j)
            do while (x(i) < pivot)
                i = i+1
            end do
            do while (x(j) > pivot)
                j = j-1
            end do
            if (i > j) exit
            value = x(i)
            x(i) = x(j)
            x(j) = value
            i = i+1
            j = j-1
        end do
        if (j-low < high-i) then
            call sort_integers(x(low:j))
            low = i
        else
            call sort_integers(x(i:high))
            high = j
        end if
    end do
    do i = low+1, high
        value = x(i)
        j = i-1
        do while (j >= low)
            if (x(j) <= value) exit
            x(j+1) = x(j)
            j = j-1
        end do
        x(j+1) = value
    end do
end subroutine
end module
