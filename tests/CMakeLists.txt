# Fortran API tests source code
set(linalg_test_sources
    linalg_test.f90
    test_core.f90
    test_qr.f90
    test_svd.f90
    test_least_squares.f90
    test_cholesky.f90
    test_eigen.f90
    test_mtx_inverse.f90
    test_misc.f90
    test_lu.f90
    test_sort.f90
    test_lq.f90
    test_sparse.f90
    test_rz.f90
)

# Dependencies
find_package(fortran_test_helper QUIET)
if (NOT fortran_test_helper_FOUND)
    include(FetchContent)
    FetchContent_Declare(
        fortran_test_helper
        GIT_TAG "origin/main"
        GIT_REPOSITORY https://github.com/jchristopherson/fortran_test_helper
    )
    set(_linalg_build_testing ${BUILD_TESTING})
    set(BUILD_TESTING OFF)
    FetchContent_MakeAvailable(fortran_test_helper)
    set(BUILD_TESTING ${_linalg_build_testing})
    set(FTH_LIBRARIES fortran_test_helper)
else()
    set(FTH_LIBRARIES fortran_test_helper::fortran_test_helper)
endif()

# Build the tests
add_executable(linalg_test ${linalg_test_sources})
if(WIN32 AND CMAKE_Fortran_COMPILER_ID MATCHES "Intel|IntelLLVM")
    # The existing aggregate test driver exceeds the default Windows stack.
    target_link_options(linalg_test PRIVATE "/Qoption,link,/STACK:33554432")
endif()
target_link_libraries(
    linalg_test
    linalg 
    ${FTH_LIBRARIES}
)
add_test(
    NAME linalg_test
    WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
    COMMAND $<TARGET_FILE:linalg_test>
)
add_executable(test_checked_eigen test_checked_eigen.f90)
target_link_libraries(test_checked_eigen PRIVATE linalg)
add_test(NAME checked_eigen COMMAND test_checked_eigen)
add_executable(test_triangular_schedule test_triangular_schedule.f90)
target_link_libraries(test_triangular_schedule PRIVATE linalg)
add_test(NAME triangular_schedule COMMAND test_triangular_schedule)
add_test(NAME triangular_schedule_bad_work COMMAND test_triangular_schedule negative)
set_tests_properties(triangular_schedule_bad_work PROPERTIES WILL_FAIL TRUE)
add_executable(test_amg test_amg.f90)
target_link_libraries(test_amg PRIVATE linalg)
add_test(NAME amg COMMAND test_amg)
add_executable(test_sparse_direct test_sparse_direct.f90)
target_link_libraries(test_sparse_direct PRIVATE linalg)
add_test(NAME sparse_direct COMMAND test_sparse_direct)
if(LINALG_BLAS_IS_MKL)
    add_executable(test_blas_threads ../optional/test_blas_threads.f90)
    target_link_libraries(test_blas_threads PRIVATE linalg)
    # Reuse the DLLs copied for TEST_SPARSE_DIRECT in shared Windows builds.
    add_dependencies(test_blas_threads test_sparse_direct)
    add_test(NAME blas_threads COMMAND test_blas_threads)
endif()
if(LINALG_ENABLE_MKL_PARDISO)
    add_executable(test_pardiso ../optional/test_pardiso.f90)
    target_link_libraries(test_pardiso PRIVATE linalg)
    add_test(NAME pardiso COMMAND test_pardiso)
endif()
if (${BUILD_SHARED_LIBS} AND WIN32)
    add_custom_command(
        TARGET test_checked_eigen POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy
        $<FILTER:$<TARGET_RUNTIME_DLLS:test_checked_eigen>,EXCLUDE,mkl_[^/]*\\.dll$>
        $<TARGET_FILE_DIR:test_checked_eigen>
        COMMAND_EXPAND_LISTS
    )
    add_custom_command(
        TARGET test_triangular_schedule POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy
        $<FILTER:$<TARGET_RUNTIME_DLLS:test_triangular_schedule>,EXCLUDE,mkl_[^/]*\\.dll$>
        $<TARGET_FILE_DIR:test_triangular_schedule>
        COMMAND_EXPAND_LISTS
    )
    add_custom_command(
        TARGET test_amg POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy
        $<FILTER:$<TARGET_RUNTIME_DLLS:test_amg>,EXCLUDE,mkl_[^/]*\\.dll$>
        $<TARGET_FILE_DIR:test_amg>
        COMMAND_EXPAND_LISTS
    )
    add_custom_command(
        TARGET test_sparse_direct POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy
        $<FILTER:$<TARGET_RUNTIME_DLLS:test_sparse_direct>,EXCLUDE,mkl_[^/]*\\.dll$>
        $<TARGET_FILE_DIR:test_sparse_direct>
        COMMAND_EXPAND_LISTS
    )
    if(LINALG_ENABLE_MKL_PARDISO)
        add_custom_command(
            TARGET test_pardiso POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy
            $<FILTER:$<TARGET_RUNTIME_DLLS:test_pardiso>,EXCLUDE,mkl_[^/]*\\.dll$>
            $<TARGET_FILE_DIR:test_pardiso>
            COMMAND_EXPAND_LISTS
        )
    endif()
endif()

# Pure function APIs report invalid input with ERROR STOP in isolated processes.
foreach(validation_case IN ITEMS
    csr_direct_bad_rhs
    csr_direct_bad_storage
    csr_lu_bad_rhs
    csr_lu_bad_pointer
    csr_gmres_bad_restart
    csr_gmres_bad_storage
    csr_gmres_bad_work
    operator_gmres_bad_restart
    csr_operator_bad_storage
    ilu_operator_bad_pointer
    ilu_operator_bad_work
    csr_eigen_bad_restart
    csr_eigen_bad_budget
    csr_eigen_budget_exhausted
)
    add_test(
        NAME ${validation_case}
        WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
        COMMAND $<TARGET_FILE:linalg_test> ${validation_case}
    )
    set_tests_properties(${validation_case} PROPERTIES WILL_FAIL TRUE)
endforeach()

foreach(test_case IN ITEMS
    basic_utility_edges
    pseudoinverse_edge_cases
    complex_rank_deficient_pseudoinverse
    zero_matrix_pseudoinverse
    least_squares_shapes
    least_squares_rank_deficient
    rz_square
    sort_index_edges
    eigen_asymm
    eigen_gen
    triangular_solve
)
    add_test(
        NAME ${test_case}
        WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
        COMMAND $<TARGET_FILE:linalg_test> ${test_case}
    )
endforeach()

if (${BUILD_SHARED_LIBS} AND WIN32)
    add_custom_command(
        TARGET linalg_test
        POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy
        $<FILTER:$<TARGET_RUNTIME_DLLS:linalg_test>,EXCLUDE,mkl_[^/]*\\.dll$>
        $<TARGET_FILE_DIR:linalg_test>
        COMMAND_EXPAND_LISTS
    )
endif()
