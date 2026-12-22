! linalg_nested_dissection.f90
! SPDX-License-Identifier: MIT
module linalg_nested_dissection
    !! Multilevel nested-dissection ordering of sparse matrices.
    !!
    !! Nested dissection removes a small set of graph vertices, the separator,
    !! that splits the graph into two unconnected halves. The halves are
    !! ordered first, recursively, and the separator last, so elimination
    !! never creates fill between the halves. Fill therefore depends on how
    !! small the separators are.
    !!
    !! Each separator is found in three steps:
    !!
    !! 1. Coarsening: connected vertices are merged in pairs until the graph
    !!    is small.
    !! 2. Initial split: several splits of the smallest graph are grown from
    !!    random vertices, and the best one is kept.
    !! 3. Refinement: the split is transferred back through the finer graphs.
    !!    At each one, vertices move out of the separator, pulling in the
    !!    neighbors that would otherwise connect the halves, while the
    !!    separator shrinks (Fiduccia-Mattheyses refinement).
    !!
    !! Unknowns that belong together, such as the displacements of one mesh
    !! node, are merged into one weighted vertex before any of this happens.
    !!
    !! Random numbers come from seeds passed as arguments. The ordering is
    !! therefore the same for every run and number of threads.
    use iso_fortran_env, only : int64, real64
    use iso_c_binding, only : c_bool
    use omp_lib, only : omp_get_max_threads, omp_get_thread_limit, &
        omp_in_parallel
    implicit none
    private
    public :: nested_dissection_order

    integer, parameter :: leaf_size = 100
        !! Graphs up to this size are ordered by minimum degree.
    integer, parameter :: coarse_size = 40
        !! Coarsening stops at this number of vertices.
    integer, parameter :: initial_trials = 4
        !! Number of splits grown on the coarsest graph.
    integer, parameter :: separator_trials = 4
        !! Largest number of independent separators to choose from.
    integer, parameter :: trial_payoff = 100
        !! Further trials follow the first only if the cube of the separator
        !! weight is at least this many times the number of stored edges. The
        !! cube is proportional to the work of factoring the separator, and
        !! the edges are to the work of a trial.
    integer, parameter :: balance_percent = 60
        !! Largest part of the total weight allowed in one half.
    integer, parameter :: refinement_passes = 8
        !! Largest number of refinement passes on each graph.
    integer, parameter :: refinement_stall = 100
        !! Moves without improvement after which a pass ends.
    integer, parameter :: maximum_depth = 100
        !! Recursion limit for graphs that cannot be divided evenly.
    integer, parameter :: task_minimum = 2000
        !! Smallest graph that is worth an OpenMP task.
    integer, parameter :: separator = 2
        !! Marks separator vertices; the halves are marked 0 and 1.

! ------------------------------------------------------------------------------
type :: graph
    !! Undirected graph with weighted vertices and edges and no self edges.
    integer :: n = 0
        !! Number of vertices.
    integer, allocatable, dimension(:) :: first
        !! Position of the first neighbor of each vertex, followed by one past
        !! the last position.
    integer, allocatable, dimension(:) :: neighbors
        !! Neighbors of all vertices.
    integer, allocatable, dimension(:) :: weights
        !! Number of matrix rows that each vertex represents.
    integer, allocatable, dimension(:) :: edges
        !! Number of original edges that each stored edge represents.
end type

! ------------------------------------------------------------------------------
type :: max_heap
    !! Binary heap with its largest key first. Entries are never updated in
    !! place: a vertex whose key changes is inserted again, and the user skips
    !! entries whose key is out of date.
    integer :: count = 0
        !! Number of stored entries.
    integer, allocatable, dimension(:) :: keys
        !! Entry keys.
    integer, allocatable, dimension(:) :: items
        !! Vertex of each entry.
contains
    procedure :: push => heap_push
    procedure :: pop => heap_pop
end type

! ------------------------------------------------------------------------------
type :: split
    !! One candidate division of a graph.
    integer, allocatable, dimension(:) :: part
        !! Half, 0 or 1, or SEPARATOR for each vertex.
    integer(int64) :: cost = huge(0_int64)
        !! Value to minimize; see SPLIT_COST.
end type

contains
! ------------------------------------------------------------------------------
subroutine nested_dissection_order(row_indices, column_indices, permutation, &
    nodes)
    !! Compute a fill-reducing symmetric permutation from the structure of A
    !! plus its transpose. Independent parts are ordered as OpenMP tasks
    !! unless the caller is already in a parallel region.
    integer, intent(in), dimension(:) :: row_indices
        !! Valid CSR row pointers of a square matrix.
    integer, intent(in), dimension(:) :: column_indices
        !! Valid CSR column indices.
    integer, intent(out), dimension(:) :: permutation
        !! New-to-original mapping with one entry per matrix row.
    integer, intent(in), optional, dimension(:) :: nodes
        !! Positive node number of each row. Rows with the same number are kept
        !! together. By default, rows with the same structure are.
    integer, allocatable, dimension(:) :: group, order, head, next, labels, &
        part
    type(graph) :: whole, regular_part
    integer :: n, i, k, position, dense_degree, regular, threads

    n = size(permutation)
    if (present(nodes)) then
        call group_by_node(nodes, group, k)
    else
        call group_by_structure(row_indices, column_indices, group, k)
    end if
    allocate(head(k), next(n))
    head = 0
    do i = n, 1, -1
        next(i) = head(group(i))
        head(group(i)) = i
    end do
    call build_graph(row_indices, column_indices, group, head, next, whole)

    ! A vertex connected to a large part of the graph would be in every
    ! separator. Order such vertices last and leave them out.
    dense_degree = max(leaf_size, int(10.0d0*sqrt(real(k))))
    allocate(part(k), order(k))
    part = 0
    regular = 0
    do i = 1, k
        if (whole%first(i+1)-whole%first(i) > dense_degree) then
            part(i) = separator
            order(k+regular-i+1) = i
        else
            regular = regular+1
        end if
    end do
    call extract_part(whole, part, 0, regular_part)
    labels = pack([(i, i=1,k)], part == 0)
    deallocate(whole%first, whole%neighbors, whole%weights, whole%edges)

    threads = 1
    if (.not.omp_in_parallel() .and. regular > task_minimum) &
        threads = min(omp_get_max_threads(), omp_get_thread_limit())
    if (threads > 1) then
        !$omp parallel default(shared) num_threads(threads)
        !$omp single
        call dissect(regular_part, labels, order(:regular), 1, 1)
        !$omp end single
        !$omp end parallel
    else if (regular > 0) then
        call dissect(regular_part, labels, order(:regular), 1, 1)
    end if

    position = 0
    do k = 1, size(order)
        i = head(order(k))
        do while (i /= 0)
            position = position+1
            permutation(position) = i
            i = next(i)
        end do
    end do
end subroutine

! ------------------------------------------------------------------------------
subroutine group_by_node(nodes, group, groups)
    !! Number the distinct node numbers from one in order of appearance.
    integer, intent(in), dimension(:) :: nodes
        !! Positive node number of each row; numbers need not be consecutive.
    integer, intent(out), allocatable, dimension(:) :: group
        !! Group of each row.
    integer, intent(out) :: groups
        !! Number of groups.
    integer, allocatable, dimension(:) :: head, next, representative
    integer :: i, k, slot

    allocate(group(size(nodes)), head(size(nodes)), next(size(nodes)), &
        representative(size(nodes)))
    head = 0
    groups = 0
    do i = 1, size(nodes)
        slot = modulo(nodes(i),size(nodes))+1
        k = head(slot)
        do while (k /= 0)
            if (representative(k) == nodes(i)) exit
            k = next(k)
        end do
        if (k == 0) then
            groups = groups+1
            k = groups
            representative(k) = nodes(i)
            next(k) = head(slot)
            head(slot) = k
        end if
        group(i) = k
    end do
end subroutine

! ------------------------------------------------------------------------------
subroutine group_by_structure(row_indices, column_indices, group, groups)
    !! Group rows that have the same column indices, in any order.
    integer, intent(in), dimension(:) :: row_indices
        !! CSR row pointers.
    integer, intent(in), dimension(:) :: column_indices
        !! CSR column indices.
    integer, intent(out), allocatable, dimension(:) :: group
        !! Group of each row.
    integer, intent(out) :: groups
        !! Number of groups.
    integer, allocatable, dimension(:) :: head, next, representative, mark
    integer(int64) :: total
    integer :: n, i, j, k, p, slot

    n = size(row_indices)-1
    allocate(group(n), head(n), next(n), representative(n), mark(n))
    head = 0
    mark = 0
    groups = 0
    do i = 1, n
        total = 0_int64
        do p = row_indices(i), row_indices(i+1)-1
            total = total+column_indices(p)
            mark(column_indices(p)) = i
        end do
        slot = int(modulo(total,int(n,int64)))+1
        k = head(slot)
        candidates: do while (k /= 0)
            j = representative(k)
            if (row_indices(j+1)-row_indices(j) == &
                row_indices(i+1)-row_indices(i)) then
                do p = row_indices(j), row_indices(j+1)-1
                    if (mark(column_indices(p)) /= i) exit
                end do
                if (p == row_indices(j+1)) exit candidates
            end if
            k = next(k)
        end do candidates
        if (k == 0) then
            groups = groups+1
            k = groups
            representative(k) = i
            next(k) = head(slot)
            head(slot) = k
        end if
        group(i) = k
    end do
end subroutine

! ------------------------------------------------------------------------------
subroutine build_graph(row_indices, column_indices, group, head, next, g)
    !! Connect groups that share an entry of the matrix or its transpose.
    integer, intent(in), dimension(:) :: row_indices
        !! CSR row pointers.
    integer, intent(in), dimension(:) :: column_indices
        !! CSR column indices.
    integer, intent(in), dimension(:) :: group
        !! Group of each row.
    integer, intent(in), dimension(:) :: head
        !! First row of each group.
    integer, intent(in), dimension(:) :: next
        !! Next row in the same group, or zero.
    type(graph), intent(out) :: g
        !! Graph with one vertex per group.
    integer, allocatable, dimension(:) :: first, to, back_first, back, mark, &
        neighbors
    integer :: n, i, j, k, p, row

    n = size(head)
    allocate(first(n+1), to(size(column_indices)), back_first(n+2), mark(n))
    g%n = n
    allocate(g%first(n+1), g%weights(n))

    ! Collect the distinct groups reached from each group.
    mark = 0
    back_first = 0
    k = 0
    do i = 1, n
        first(i) = k+1
        mark(i) = i
        g%weights(i) = 0
        row = head(i)
        do while (row /= 0)
            g%weights(i) = g%weights(i)+1
            do p = row_indices(row), row_indices(row+1)-1
                j = group(column_indices(p))
                if (mark(j) == i) cycle
                mark(j) = i
                k = k+1
                to(k) = j
                back_first(j+2) = back_first(j+2)+1
            end do
            row = next(row)
        end do
    end do
    first(n+1) = k+1

    ! Transpose, then merge both directions.
    allocate(back(k), neighbors(2_int64*k))
    back_first(1:2) = 1
    do i = 3, n+2
        back_first(i) = back_first(i)+back_first(i-1)
    end do
    do i = 1, n
        do p = first(i), first(i+1)-1
            j = to(p)
            back(back_first(j+1)) = i
            back_first(j+1) = back_first(j+1)+1
        end do
    end do
    mark = 0
    k = 0
    do i = 1, n
        g%first(i) = k+1
        do p = first(i), first(i+1)-1
            mark(to(p)) = i
            k = k+1
            neighbors(k) = to(p)
        end do
        do p = back_first(i), back_first(i+1)-1
            if (mark(back(p)) == i) cycle
            k = k+1
            neighbors(k) = back(p)
        end do
    end do
    g%first(n+1) = k+1
    g%neighbors = neighbors(:k)
    allocate(g%edges(k))
    g%edges = 1
end subroutine

! ------------------------------------------------------------------------------
recursive subroutine dissect(g, labels, order, seed, depth)
    !! Order one graph: both halves first, then their separator.
    type(graph), intent(in) :: g
        !! Graph to order.
    integer, intent(in), dimension(:) :: labels
        !! Vertex of the complete graph that each vertex represents.
    integer, intent(inout), dimension(:) :: order
        !! Labels in elimination order.
    integer, intent(in) :: seed
        !! Seed for this graph.
    integer, intent(in) :: depth
        !! Recursion depth.
    integer, allocatable, dimension(:) :: part
    integer :: left, right

    if (g%n <= leaf_size) then
        call minimum_degree(g, labels, order)
        return
    end if
    call find_separator(g, seed, part)
    left = count(part == 0)
    right = count(part == 1)
    if (left == 0 .or. right == 0 .or. depth >= maximum_depth) then
        order = labels
        return
    end if
    ! Both halves are tasks because a TASKWAIT within the second half would
    ! otherwise also wait for the first.
    !$omp task default(shared) if(g%n > task_minimum)
    call dissect_part(g, labels, part, 0, order(:left), &
        derived_seed(seed,1), depth+1)
    !$omp end task
    !$omp task default(shared) if(g%n > task_minimum)
    call dissect_part(g, labels, part, 1, order(left+1:left+right), &
        derived_seed(seed,2), depth+1)
    !$omp end task
    !$omp taskwait
    order(left+right+1:) = pack(labels, part == separator)
end subroutine

! ------------------------------------------------------------------------------
recursive subroutine dissect_part(g, labels, part, side, order, seed, depth)
    !! Extract and order one half of a divided graph.
    type(graph), intent(in) :: g
        !! Divided graph.
    integer, intent(in), dimension(:) :: labels
        !! Vertex of the complete graph that each vertex represents.
    integer, intent(in), dimension(:) :: part
        !! Half or separator of each vertex.
    integer, intent(in) :: side
        !! Half to order.
    integer, intent(inout), dimension(:) :: order
        !! Labels of this half in elimination order.
    integer, intent(in) :: seed
        !! Seed for this half.
    integer, intent(in) :: depth
        !! Recursion depth of this half.
    type(graph) :: half

    call extract_part(g, part, side, half)
    call dissect(half, pack(labels, part == side), order, seed, depth)
end subroutine

! ------------------------------------------------------------------------------
subroutine extract_part(g, part, side, subgraph)
    !! Copy the vertices of one part and the edges between them.
    type(graph), intent(in) :: g
        !! Divided graph.
    integer, intent(in), dimension(:) :: part
        !! Part of each vertex.
    integer, intent(in) :: side
        !! Part to copy.
    type(graph), intent(out) :: subgraph
        !! Vertices of the part, in their original order.
    integer, allocatable, dimension(:) :: number
    integer :: i, j, k, n, p

    allocate(number(g%n))
    n = 0
    k = 0
    do i = 1, g%n
        if (part(i) /= side) cycle
        n = n+1
        number(i) = n
        k = k+g%first(i+1)-g%first(i)
    end do
    subgraph%n = n
    allocate(subgraph%first(n+1), subgraph%weights(n), &
        subgraph%neighbors(k), subgraph%edges(k))
    n = 0
    k = 0
    do i = 1, g%n
        if (part(i) /= side) cycle
        n = n+1
        subgraph%first(n) = k+1
        subgraph%weights(n) = g%weights(i)
        do p = g%first(i), g%first(i+1)-1
            j = g%neighbors(p)
            if (part(j) /= side) cycle
            k = k+1
            subgraph%neighbors(k) = number(j)
            subgraph%edges(k) = g%edges(p)
        end do
    end do
    subgraph%first(n+1) = k+1
end subroutine

! ------------------------------------------------------------------------------
subroutine minimum_degree(g, labels, order)
    !! Order a small graph by eliminating the vertex with the fewest remaining
    !! neighboring rows first, using a dense connection table.
    type(graph), intent(in) :: g
        !! Graph with at most LEAF_SIZE vertices.
    integer, intent(in), dimension(:) :: labels
        !! Label of each vertex.
    integer, intent(inout), dimension(:) :: order
        !! Labels in elimination order.
    logical(c_bool) :: connected(leaf_size,leaf_size)
    integer :: degree(leaf_size), remaining(leaf_size), adjacent(leaf_size)
    integer :: i, j, k, m, p, v, best

    connected(:,:g%n) = .false._c_bool
    do i = 1, g%n
        remaining(i) = i
        degree(i) = 0
        do p = g%first(i), g%first(i+1)-1
            connected(g%neighbors(p),i) = .true._c_bool
            degree(i) = degree(i)+g%weights(g%neighbors(p))
        end do
    end do
    do k = 1, g%n
        best = 1
        do j = 2, g%n-k+1
            if (degree(remaining(j)) < degree(remaining(best))) best = j
        end do
        v = remaining(best)
        remaining(best) = remaining(g%n-k+1)
        order(k) = labels(v)
        m = 0
        do j = 1, g%n-k
            if (.not.connected(remaining(j),v)) cycle
            m = m+1
            adjacent(m) = remaining(j)
        end do
        ! Elimination connects all remaining neighbors to each other.
        do i = 1, m
            degree(adjacent(i)) = degree(adjacent(i))-g%weights(v)
            do j = 1, m
                if (i == j .or. connected(adjacent(j),adjacent(i))) cycle
                connected(adjacent(j),adjacent(i)) = .true._c_bool
                degree(adjacent(i)) = degree(adjacent(i))+ &
                    g%weights(adjacent(j))
            end do
        end do
    end do
end subroutine

! ------------------------------------------------------------------------------
subroutine find_separator(g, seed, part)
    !! Find a separator, and try to improve on it where that is worthwhile.
    type(graph), intent(in) :: g
        !! Graph to divide.
    integer, intent(in) :: seed
        !! Seed for this graph.
    integer, intent(out), allocatable, dimension(:) :: part
        !! Half or separator of each vertex.
    type(split) :: trials(separator_trials)
    real(real64) :: weight
    integer :: i

    call bisect(g, seed, trials(1)%part)
    trials(1)%cost = split_cost(g, trials(1)%part)
    weight = sum(real(g%weights,real64), mask=trials(1)%part == separator)
    if (weight**3 >= real(trial_payoff,real64)*g%first(g%n+1)) then
        do i = 2, separator_trials
            !$omp task default(shared) firstprivate(i) if(g%n > task_minimum)
            call bisect(g, derived_seed(seed,i+1), trials(i)%part)
            trials(i)%cost = split_cost(g, trials(i)%part)
            !$omp end task
        end do
        !$omp taskwait
    end if
    ! gfortran 15 mishandles MOVE_ALLOC when this subscript is an expression.
    i = minloc(trials%cost, 1)
    call move_alloc(trials(i)%part, part)
end subroutine

! ------------------------------------------------------------------------------
recursive subroutine bisect(g, seed, part)
    !! Divide a graph by dividing a coarser one and refining the result.
    type(graph), intent(in) :: g
        !! Graph to divide.
    integer, intent(in) :: seed
        !! Seed for this graph.
    integer, intent(out), allocatable, dimension(:) :: part
        !! Half or separator of each vertex.
    type(split) :: trial, best
    type(graph) :: coarse
    integer, allocatable, dimension(:) :: map, coarse_part
    integer :: i, state

    state = seed
    if (g%n > coarse_size) then
        call coarsen(g, state, coarse, map)
        if (coarse%n <= int(0.95d0*g%n)) then
            call bisect(coarse, state, coarse_part)
            allocate(part(g%n))
            do i = 1, g%n
                part(i) = coarse_part(map(i))
            end do
            call refine(g, part)
            return
        end if
    end if
    allocate(trial%part(g%n))
    do i = 1, initial_trials
        call grow_half(g, state, trial%part)
        call refine(g, trial%part)
        trial%cost = split_cost(g, trial%part)
        if (trial%cost < best%cost) best = trial
    end do
    call move_alloc(best%part, part)
end subroutine

! ------------------------------------------------------------------------------
function split_cost(g, part) result(cost)
    !! Rate a split by its separator weight, then by its balance. Exceeding the
    !! balance limit costs far more than any separator.
    type(graph), intent(in) :: g
        !! Divided graph.
    integer, intent(in), dimension(:) :: part
        !! Half or separator of each vertex.
    integer(int64) :: cost
        !! Value to minimize.
    integer(int64) :: weight(0:2), total, limit
    integer :: i

    weight = 0_int64
    do i = 1, g%n
        weight(part(i)) = weight(part(i))+g%weights(i)
    end do
    total = sum(weight)
    limit = total*balance_percent/100
    cost = weight(separator)*1000_int64+ &
        max(0_int64,maxval(weight(0:1))-limit)*1000000_int64+ &
        abs(weight(0)-weight(1))*100_int64/total
end function

! ------------------------------------------------------------------------------
subroutine coarsen(g, state, coarse, map)
    !! Merge pairs of vertices, preferring those joined by the heaviest edge.
    type(graph), intent(in) :: g
        !! Graph to coarsen.
    integer, intent(inout) :: state
        !! Random number state.
    type(graph), intent(out) :: coarse
        !! Coarser graph.
    integer, intent(out), allocatable, dimension(:) :: map
        !! Coarse vertex that contains each vertex.
    integer, allocatable, dimension(:) :: mate, visit, position, waiting
    integer :: i, j, k, p, t, v, best, heaviest, limit

    allocate(mate(g%n), visit(g%n), map(g%n), waiting(0:g%n))
    do i = 1, g%n
        visit(i) = i
    end do
    do i = g%n, 2, -1
        j = random_index(state, i)
        t = visit(i)
        visit(i) = visit(j)
        visit(j) = t
    end do
    ! Very heavy vertices would make a balanced split impossible.
    limit = max(int(1.5d0*sum(int(g%weights,int64))/coarse_size), &
        2*maxval(g%weights))
    mate = 0
    waiting = 0
    do i = 1, g%n
        v = visit(i)
        if (mate(v) /= 0) cycle
        best = 0
        heaviest = 0
        do p = g%first(v), g%first(v+1)-1
            j = g%neighbors(p)
            if (mate(j) /= 0 .or. g%edges(p) <= heaviest) cycle
            if (g%weights(v)+g%weights(j) > limit) cycle
            heaviest = g%edges(p)
            best = j
        end do
        if (best == 0) then
            ! Without a free neighbor, pair with another such vertex that has
            ! the same first neighbor, or that also has no neighbors at all.
            j = 0
            if (g%first(v+1) > g%first(v)) j = g%neighbors(g%first(v))
            best = waiting(j)
            if (best /= 0) then
                if (g%weights(v)+g%weights(best) > limit) best = 0
            end if
            if (best == 0) then
                best = v
                waiting(j) = v
            else
                waiting(j) = 0
            end if
        end if
        mate(v) = best
        mate(best) = v
    end do

    ! Number pairs by their first vertex so that memory access stays local.
    k = 0
    do i = 1, g%n
        if (mate(i) < i) cycle
        k = k+1
        map(i) = k
        map(mate(i)) = k
    end do
    coarse%n = k
    allocate(coarse%first(k+1), coarse%weights(k), position(k), &
        coarse%neighbors(size(g%neighbors)), coarse%edges(size(g%neighbors)))
    position = 0
    k = 0
    do i = 1, g%n
        if (mate(i) < i) cycle
        t = map(i)
        coarse%first(t) = k+1
        coarse%weights(t) = 0
        v = i
        do
            coarse%weights(t) = coarse%weights(t)+g%weights(v)
            do p = g%first(v), g%first(v+1)-1
                j = map(g%neighbors(p))
                if (j == t) cycle
                if (position(j) < coarse%first(t)) then
                    k = k+1
                    position(j) = k
                    coarse%neighbors(k) = j
                    coarse%edges(k) = g%edges(p)
                else
                    coarse%edges(position(j)) = coarse%edges(position(j))+ &
                        g%edges(p)
                end if
            end do
            if (v == mate(i)) exit
            v = mate(i)
        end do
    end do
    coarse%first(coarse%n+1) = k+1
end subroutine

! ------------------------------------------------------------------------------
subroutine grow_half(g, state, part)
    !! Collect half of the weight breadth first from a random vertex. Vertices
    !! of that half next to the other half become the separator.
    type(graph), intent(in) :: g
        !! Graph to divide.
    integer, intent(inout) :: state
        !! Random number state.
    integer, intent(out), dimension(:) :: part
        !! Half or separator of each vertex.
    integer, allocatable, dimension(:) :: queue
    logical, allocatable, dimension(:) :: queued
    integer(int64) :: total, weight
    integer :: i, p, v, head, tail

    allocate(queue(g%n), queued(g%n))
    queued = .false.
    part = 1
    total = sum(int(g%weights,int64))
    weight = 0_int64
    head = 1
    tail = 0
    v = random_index(state, g%n)
    do while (2_int64*weight < total)
        if (head > tail) then
            do while (queued(v))
                v = modulo(v,g%n)+1
            end do
            tail = tail+1
            queue(tail) = v
            queued(v) = .true.
        end if
        i = queue(head)
        head = head+1
        part(i) = 0
        weight = weight+g%weights(i)
        do p = g%first(i), g%first(i+1)-1
            if (queued(g%neighbors(p))) cycle
            tail = tail+1
            queue(tail) = g%neighbors(p)
            queued(g%neighbors(p)) = .true.
        end do
    end do
    do i = 1, g%n
        if (part(i) /= 0) cycle
        do p = g%first(i), g%first(i+1)-1
            if (part(g%neighbors(p)) /= 1) cycle
            part(i) = separator
            exit
        end do
    end do
end subroutine

! ------------------------------------------------------------------------------
subroutine refine(g, part)
    !! Shrink the separator by moving its vertices into the halves.
    !!
    !! Moving V to one half pulls its neighbors in the other half into the
    !! separator. The gain of the move is the weight of V less the weight that
    !! it pulls in. A pass always takes the best move, even a harmful one, so
    !! that it can leave a local minimum. It moves each vertex at most once and
    !! finally returns to the best split that it encountered.
    type(graph), intent(in) :: g
        !! Divided graph.
    integer, intent(inout), dimension(:) :: part
        !! Half or separator of each vertex.
    integer, parameter :: just_pulled = 3
    type(max_heap) :: heap(0:1)
    integer, allocatable, dimension(:,:) :: gain
    integer, allocatable, dimension(:) :: moved_in, moved, pulled, pulled_first
    integer(int64) :: weight(0:3), limit, best_separator, best_half
    integer :: i, k, p, q, u, v, side, other, pass, moves, pulls, best_moves, &
        stalled

    allocate(gain(g%n,0:1), moved_in(g%n), moved(g%n), pulled(2*g%n), &
        pulled_first(g%n+1))
    weight = 0_int64
    do i = 1, g%n
        weight(part(i)) = weight(part(i))+g%weights(i)
    end do
    limit = max(sum(weight)*balance_percent/100, &
        (sum(weight)+1_int64)/2_int64+maxval(g%weights))
    moved_in = 0
    do pass = 1, refinement_passes
        heap%count = 0
        moves = 0
        pulls = 0
        best_moves = 0
        stalled = 0
        best_separator = weight(separator)
        best_half = maxval(weight(0:1))
        do i = 1, g%n
            if (part(i) == separator) call insert(i)
        end do
        do while (moves < g%n .and. stalled < refinement_stall)
            ! Drop entries that a later change or move made out of date.
            do side = 0, 1
                do while (heap(side)%count > 0)
                    v = heap(side)%items(1)
                    if (part(v) == separator .and. moved_in(v) /= pass .and. &
                        heap(side)%keys(1) == gain(v,side)) exit
                    call heap(side)%pop()
                end do
            end do
            if (all(heap%count == 0)) exit
            if (heap(0)%count == 0) then
                side = 1
            else if (heap(1)%count == 0) then
                side = 0
            else if (heap(0)%keys(1) /= heap(1)%keys(1)) then
                side = merge(0, 1, heap(0)%keys(1) > heap(1)%keys(1))
            else
                side = merge(0, 1, weight(0) <= weight(1))
            end if
            if (weight(side) >= limit .and. heap(1-side)%count > 0) &
                side = 1-side
            other = 1-side
            v = heap(side)%items(1)
            call heap(side)%pop()
            if (weight(side)+g%weights(v) > limit) cycle

            moves = moves+1
            moved(moves) = v
            if (side == 1) moved(moves) = -v
            moved_in(v) = pass
            pulled_first(moves) = pulls+1
            part(v) = side
            weight(separator) = weight(separator)-g%weights(v)
            weight(side) = weight(side)+g%weights(v)
            do p = g%first(v), g%first(v+1)-1
                u = g%neighbors(p)
                if (part(u) == other) then
                    part(u) = just_pulled
                    weight(other) = weight(other)-g%weights(u)
                    weight(separator) = weight(separator)+g%weights(u)
                    pulls = pulls+1
                    pulled(pulls) = u
                else if (part(u) == separator .and. moved_in(u) /= pass) then
                    gain(u,other) = gain(u,other)-g%weights(v)
                    call heap(other)%push(gain(u,other), u)
                end if
            end do
            do q = pulled_first(moves), pulls
                u = pulled(q)
                do p = g%first(u), g%first(u+1)-1
                    k = g%neighbors(p)
                    if (part(k) /= separator .or. moved_in(k) == pass) cycle
                    gain(k,side) = gain(k,side)+g%weights(u)
                    call heap(side)%push(gain(k,side), k)
                end do
            end do
            do q = pulled_first(moves), pulls
                part(pulled(q)) = separator
            end do
            do q = pulled_first(moves), pulls
                if (moved_in(pulled(q)) /= pass) call insert(pulled(q))
            end do

            if (weight(separator) < best_separator .or. &
                (weight(separator) == best_separator .and. &
                maxval(weight(0:1)) < best_half)) then
                best_separator = weight(separator)
                best_half = maxval(weight(0:1))
                best_moves = moves
                stalled = 0
            else
                stalled = stalled+1
            end if
        end do

        ! Undo the moves after the best split.
        pulled_first(moves+1) = pulls+1
        do i = moves, best_moves+1, -1
            v = abs(moved(i))
            side = merge(0, 1, moved(i) > 0)
            other = 1-side
            do q = pulled_first(i), pulled_first(i+1)-1
                u = pulled(q)
                part(u) = other
                weight(separator) = weight(separator)-g%weights(u)
                weight(other) = weight(other)+g%weights(u)
            end do
            part(v) = separator
            weight(side) = weight(side)-g%weights(v)
            weight(separator) = weight(separator)+g%weights(v)
        end do
        if (best_moves == 0) exit
    end do
contains
    subroutine insert(vertex)
        !! Compute both gains of a separator vertex and make it movable.
        integer, intent(in) :: vertex
            !! Separator vertex.
        integer :: neighbor, position, reached(0:3)

        reached = 0
        do position = g%first(vertex), g%first(vertex+1)-1
            neighbor = g%neighbors(position)
            reached(part(neighbor)) = reached(part(neighbor))+ &
                g%weights(neighbor)
        end do
        gain(vertex,0) = g%weights(vertex)-reached(1)
        gain(vertex,1) = g%weights(vertex)-reached(0)
        call heap(0)%push(gain(vertex,0), vertex)
        call heap(1)%push(gain(vertex,1), vertex)
    end subroutine
end subroutine

! ------------------------------------------------------------------------------
subroutine heap_push(this, key, item)
    !! Insert an entry, enlarging the heap when needed.
    class(max_heap), intent(inout) :: this
        !! Heap to change.
    integer, intent(in) :: key
        !! Key of the entry.
    integer, intent(in) :: item
        !! Vertex of the entry.
    integer, allocatable, dimension(:) :: larger
    integer :: child, parent

    if (.not.allocated(this%keys)) allocate(this%keys(256), this%items(256))
    if (this%count == size(this%keys)) then
        allocate(larger(2*this%count))
        larger(:this%count) = this%keys
        call move_alloc(larger, this%keys)
        allocate(larger(2*this%count))
        larger(:this%count) = this%items
        call move_alloc(larger, this%items)
    end if
    this%count = this%count+1
    child = this%count
    do while (child > 1)
        parent = child/2
        if (this%keys(parent) >= key) exit
        this%keys(child) = this%keys(parent)
        this%items(child) = this%items(parent)
        child = parent
    end do
    this%keys(child) = key
    this%items(child) = item
end subroutine

! ------------------------------------------------------------------------------
subroutine heap_pop(this)
    !! Remove the first entry of a nonempty heap.
    class(max_heap), intent(inout) :: this
        !! Heap to change.
    integer :: child, parent, key, item

    key = this%keys(this%count)
    item = this%items(this%count)
    this%count = this%count-1
    parent = 1
    do
        child = 2*parent
        if (child > this%count) exit
        if (child < this%count) then
            if (this%keys(child+1) > this%keys(child)) child = child+1
        end if
        if (this%keys(child) <= key) exit
        this%keys(parent) = this%keys(child)
        this%items(parent) = this%items(child)
        parent = child
    end do
    this%keys(parent) = key
    this%items(parent) = item
end subroutine

! ------------------------------------------------------------------------------
function random_index(state, n) result(index)
    !! Advance a linear congruential generator and select an index.
    integer, intent(inout) :: state
        !! Generator state between 1 and 2**31-2.
    integer, intent(in) :: n
        !! Number of choices.
    integer :: index
        !! Selected index between 1 and N.
    state = int(modulo(int(state,int64)*48271_int64, 2147483647_int64))
    index = modulo(state,n)+1
end function

! ------------------------------------------------------------------------------
pure function derived_seed(seed, branch) result(child)
    !! Derive an independent seed for one branch of the computation.
    integer, intent(in) :: seed
        !! Seed of the parent.
    integer, intent(in) :: branch
        !! Number of the branch.
    integer :: child
        !! Seed between 1 and 2**31-2.
    child = int(modulo(int(seed,int64)*69621_int64+ &
        int(branch,int64)*1000003_int64, 2147483646_int64))+1
end function
end module
