add_executable(linalg_gmres_benchmark linalg_gmres_benchmark.f90)
target_link_libraries(linalg_gmres_benchmark PRIVATE linalg)
add_executable(linalg_level_benchmark linalg_level_benchmark.f90)
target_link_libraries(linalg_level_benchmark PRIVATE linalg)
add_executable(linalg_amg_benchmark linalg_amg_benchmark.f90)
target_link_libraries(linalg_amg_benchmark PRIVATE linalg)
add_executable(linalg_elasticity_benchmark linalg_elasticity_benchmark.f90)
target_link_libraries(linalg_elasticity_benchmark PRIVATE linalg)
set_source_files_properties(linalg_elasticity_benchmark.f90
    PROPERTIES Fortran_PREPROCESS ON)
if(LINALG_ENABLE_MKL_PARDISO)
    target_compile_definitions(linalg_elasticity_benchmark
        PRIVATE LINALG_HAVE_MKL_PARDISO)
endif()
if (BUILD_SHARED_LIBS AND WIN32)
    foreach(bench_target IN ITEMS
        linalg_gmres_benchmark
        linalg_level_benchmark
        linalg_amg_benchmark
        linalg_elasticity_benchmark
    )
        add_custom_command(
            TARGET ${bench_target} POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy
            $<FILTER:$<TARGET_RUNTIME_DLLS:${bench_target}>,EXCLUDE,mkl_[^/]*\\.dll$>
            $<TARGET_FILE_DIR:${bench_target}>
            COMMAND_EXPAND_LISTS
        )
    endforeach()
endif()
