# Small serial reference problems use the same Tet4 flow, ALE and solid
# kernels as eonsim. Keep their dense Newton driver off the distributed path.
add_library(eonsim_valve_physics STATIC
    src/physics/valve/model.cpp
    src/physics/valve/shell.cpp
    src/physics/valve/contact.cpp
    src/physics/valve/immersed.cpp
    src/physics/valve/solve.cpp
    src/physics/valve/output.cpp)
target_link_libraries(eonsim_valve_physics PUBLIC EONSim::kernels EONSimBLAS::BLASLAPACK)
add_executable(eonsim_valve apps/valve_main.cpp)
target_link_libraries(eonsim_valve PRIVATE eonsim_valve_physics)

if(BUILD_TESTING)
    enable_testing()
    foreach(part IN ITEMS shell contact immersed dry seal coupled)
        set(name "verify_valve_${part}")
        add_executable(${name} "tests/valve/${part}.cpp")
        target_link_libraries(${name} PRIVATE eonsim_valve_physics)
        add_test(NAME ${name} COMMAND ${name})
        set_tests_properties(${name} PROPERTIES TIMEOUT 180 PROCESSORS 1 LABELS "core;rank-1"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    endforeach()
endif()
