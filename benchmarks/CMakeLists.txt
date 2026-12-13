# Sparse benchmark: ARPACK eigen solves that exercise the parallel CSR matvec
add_executable(linalg_sparse_benchmark linalg_sparse_benchmark.f90)
target_link_libraries(linalg_sparse_benchmark linalg)

add_subdirectory(gmres)
