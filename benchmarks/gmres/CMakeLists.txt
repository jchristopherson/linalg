add_executable(linalg_gmres_benchmark linalg_gmres_benchmark.f90)
target_link_libraries(linalg_gmres_benchmark PRIVATE linalg)
add_executable(linalg_level_benchmark linalg_level_benchmark.f90)
target_link_libraries(linalg_level_benchmark PRIVATE linalg)
add_executable(linalg_amg_benchmark linalg_amg_benchmark.f90)
target_link_libraries(linalg_amg_benchmark PRIVATE linalg)
add_executable(linalg_elasticity_benchmark linalg_elasticity_benchmark.f90)
target_link_libraries(linalg_elasticity_benchmark PRIVATE linalg)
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
            $<TARGET_RUNTIME_DLLS:${bench_target}>
            $<TARGET_FILE_DIR:${bench_target}>
            COMMAND_EXPAND_LISTS
        )
    endforeach()
endif()
