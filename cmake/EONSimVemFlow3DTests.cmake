# Keep the geometric kernels independent of the MPI and PETSc implementations.
foreach(part IN ITEMS element vessel transport2 ale2 quadratic wall reconstruction)
    add_executable(verify_vem_flow3d_${part} tests/verify_vem_flow3d_${part}.cpp)
    target_link_libraries(verify_vem_flow3d_${part} PRIVATE EONSim::flow3d_kernels)
    add_test(NAME vem_flow3d_${part} COMMAND verify_vem_flow3d_${part})
    set_tests_properties(vem_flow3d_${part} PROPERTIES TIMEOUT 30 LABELS "core;rank-1")
endforeach()

function(eonsim_flow3d_mpi_test name target ranks)
    add_test(NAME ${name} COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${ranks}
        ${MPIEXEC_PREFLAGS} $<TARGET_FILE:${target}> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(${name} PROPERTIES TIMEOUT 120 PROCESSORS ${ranks}
        LABELS "core;rank-${ranks}" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
endfunction()

add_executable(verify_vem_flow3d_mpi tests/verify_vem_flow3d_mpi.cpp)
target_link_libraries(verify_vem_flow3d_mpi PRIVATE EONSim::flow3d)
foreach(ranks IN ITEMS 1 2 4)
    eonsim_flow3d_mpi_test(vem_flow3d_mpi${ranks} verify_vem_flow3d_mpi ${ranks})
endforeach()
add_executable(verify_vem_flow3d_coupled tests/verify_vem_flow3d_coupled.cpp)
target_link_libraries(verify_vem_flow3d_coupled PRIVATE EONSim::flow3d)
eonsim_flow3d_mpi_test(vem_flow3d_coupled_mpi2 verify_vem_flow3d_coupled 2)

add_executable(verify_vem_flow3d_robust tests/verify_vem_flow3d_robust.cpp)
target_link_libraries(verify_vem_flow3d_robust PRIVATE EONSim::flow3d)
eonsim_flow3d_mpi_test(vem_flow3d_robust_mpi2 verify_vem_flow3d_robust 2)

foreach(part IN ITEMS transient2 vessel2 bdf2)
    add_executable(verify_vem_flow3d_${part} tests/verify_vem_flow3d_${part}.cpp)
    target_link_libraries(verify_vem_flow3d_${part} PRIVATE EONSim::flow3d)
    eonsim_flow3d_mpi_test(vem_flow3d_${part}_mpi2 verify_vem_flow3d_${part} 2)
endforeach()

add_executable(verify_vem_flow3d_ns2 tests/verify_vem_flow3d_ns2.cpp)
target_link_libraries(verify_vem_flow3d_ns2 PRIVATE EONSim::flow3d)
eonsim_flow3d_mpi_test(vem_flow3d_ns2_mpi2 verify_vem_flow3d_ns2 2)

add_executable(verify_vem_flow3d_stokes2 tests/verify_vem_flow3d_stokes2.cpp)
target_link_libraries(verify_vem_flow3d_stokes2 PRIVATE EONSim::flow3d)
eonsim_flow3d_mpi_test(vem_flow3d_stokes2_mpi2 verify_vem_flow3d_stokes2 2)

add_executable(verify_vem_flow3d_vessel_fsi tests/verify_vem_flow3d_vessel_fsi.cpp)
target_link_libraries(verify_vem_flow3d_vessel_fsi PRIVATE EONSim::flow3d)
eonsim_flow3d_mpi_test(vem_flow3d_vessel_fsi_mpi2 verify_vem_flow3d_vessel_fsi 2)

add_executable(verify_vem_flow3d_matrix_free tests/verify_vem_flow3d_matrix_free.cpp)
target_link_libraries(verify_vem_flow3d_matrix_free PRIVATE EONSim::flow3d)
eonsim_flow3d_mpi_test(vem_flow3d_matrix_free_mpi2 verify_vem_flow3d_matrix_free 2)

add_executable(verify_vem_flow3d_rotation_ale tests/verify_vem_flow3d_rotation_ale.cpp)
target_link_libraries(verify_vem_flow3d_rotation_ale PRIVATE EONSim::flow3d)
eonsim_flow3d_mpi_test(vem_flow3d_rotation_ale_mpi2 verify_vem_flow3d_rotation_ale 2)

add_executable(verify_vem_flow3d_petsc tests/verify_vem_flow3d_petsc.cpp)
target_link_libraries(verify_vem_flow3d_petsc PRIVATE EONSim::flow3d_petsc)
eonsim_flow3d_mpi_test(vem_flow3d_petsc_mpi2 verify_vem_flow3d_petsc 2)

add_test(NAME vem_flow3d_cli COMMAND "${Python3_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_vem_flow3d.py"
    --executable $<TARGET_FILE:eonsim-vem-flow3d> --mpiexec "${MPIEXEC_EXECUTABLE}"
    "--numproc-flag=${MPIEXEC_NUMPROC_FLAG}" --ranks 1 2 4 --check-fieldsplit)
set_tests_properties(vem_flow3d_cli PROPERTIES TIMEOUT 240 PROCESSORS 4
    LABELS "core;rank-1;rank-2;rank-4" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
