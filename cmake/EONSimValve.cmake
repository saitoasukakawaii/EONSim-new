# Keep MPI/PETSc out of the local surface physics and reference integrator.
add_library(eonsim_valve_physics STATIC
    src/physics/valve/model.cpp
    src/physics/valve/shell.cpp
    src/physics/valve/contact.cpp
    src/physics/valve/immersed.cpp
    src/physics/valve/gap_flux.cpp
    src/physics/valve/solve.cpp
    src/physics/valve/output.cpp)
target_link_libraries(eonsim_valve_physics PUBLIC EONSim::kernels EONSimBLAS::BLASLAPACK)
add_library(eonsim_valve_mpi STATIC src/physics/valve/distributed.cpp)
target_link_libraries(eonsim_valve_mpi PUBLIC eonsim_valve_physics EONSim::algebra)
add_executable(eonsim_valve apps/valve_main.cpp)
target_link_libraries(eonsim_valve PRIVATE eonsim_valve_mpi)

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
    add_executable(verify_valve_distributed tests/valve/distributed.cpp)
    target_link_libraries(verify_valve_distributed PRIVATE eonsim_valve_mpi)
    foreach(ranks IN ITEMS 1 2 4)
        add_test(NAME verify_valve_distributed_mpi${ranks}
            COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${ranks}
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_valve_distributed> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(verify_valve_distributed_mpi${ranks} PROPERTIES TIMEOUT 240
            PROCESSORS ${ranks} LABELS "core;mpi-failure;rank-${ranks}"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    endforeach()
endif()
