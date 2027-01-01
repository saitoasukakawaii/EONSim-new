# Included from the root directory: keep CTest names, working paths and target scope unchanged.
    enable_testing()
    foreach(test IN ITEMS nurbs nurbs_orientation)
        add_executable(verify_${test} tests/verify_${test}.cpp)
        target_link_libraries(verify_${test} PRIVATE EONSim::geometry)
        add_test(NAME ${test} COMMAND verify_${test})
        set_tests_properties(${test} PROPERTIES TIMEOUT 30 LABELS "core;rank-1")
    endforeach()
    foreach(test IN ITEMS nurbs_fsi nurbs_low_order nurbs_transfer nurbs_port nurbs_branched)
        add_executable(verify_${test} tests/verify_${test}.cpp)
        target_link_libraries(verify_${test} PRIVATE EONSim::kernels)
        add_test(NAME ${test} COMMAND verify_${test})
        set_tests_properties(${test} PROPERTIES TIMEOUT 60 LABELS "core;rank-1")
    endforeach()
    add_executable(verify_nurbs_pulse tests/verify_nurbs_pulse.cpp)
    target_link_libraries(verify_nurbs_pulse PRIVATE EONSim::physics)
    add_test(NAME nurbs_pulse COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 1
        ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_nurbs_pulse> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(nurbs_pulse PROPERTIES TIMEOUT 120 LABELS "core;rank-1"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_executable(verify_nurbs_aorta tests/verify_nurbs_aorta.cpp)
    target_link_libraries(verify_nurbs_aorta PRIVATE EONSim::physics)
    add_executable(verify_nurbs_fsi_solver tests/verify_nurbs_fsi_solver.cpp)
    target_link_libraries(verify_nurbs_fsi_solver PRIVATE EONSim::physics)
    foreach(ranks IN ITEMS 1 2)
        add_test(NAME nurbs_aorta_mpi${ranks} COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${ranks}
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_nurbs_aorta> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(nurbs_aorta_mpi${ranks} PROPERTIES TIMEOUT 180 PROCESSORS ${ranks}
            LABELS "core;rank-${ranks}" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
        add_test(NAME nurbs_fsi_solver_mpi${ranks} COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${ranks}
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_nurbs_fsi_solver> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(nurbs_fsi_solver_mpi${ranks} PROPERTIES TIMEOUT 90 PROCESSORS ${ranks}
            LABELS "core;rank-${ranks}" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    endforeach()
    function(eonsim_arch_test name ranks level)
        add_test(NAME ${name} COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${ranks}
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_nurbs_aorta> ${MPIEXEC_POSTFLAGS}
            -nurbs_aorta_level ${level} ${ARGN})
        set_tests_properties(${name} PROPERTIES TIMEOUT 240 PROCESSORS ${ranks}
            LABELS "core;rank-${ranks}" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    endfunction()
    eonsim_arch_test(nurbs_aorta_rcr_mpi2 2 0 -nurbs_aorta_rcr true)
    eonsim_arch_test(nurbs_aorta_h1_mpi2 2 1)
    eonsim_arch_test(nurbs_aorta_h2_mpi2 2 2)
    eonsim_arch_test(nurbs_aorta_h3_mpi2 2 3)
    eonsim_arch_test(nurbs_aorta_full_h2_mpi2 2 2 -nurbs_q1_full_residual true)
    eonsim_arch_test(nurbs_aorta_h2_mpi4 4 2)
    eonsim_arch_test(nurbs_aorta_joint_mpi2 2 1 -nurbs_aorta_cross_level 1 -nurbs_aorta_rcr true)
    eonsim_arch_test(nurbs_aorta_joint_h2_mpi2 2 2 -nurbs_aorta_cross_level 1 -nurbs_aorta_rcr true)
    add_executable(verify_nurbs_cycles tests/verify_nurbs_cycles.cpp)
    target_link_libraries(verify_nurbs_cycles PRIVATE EONSim::physics)
    function(eonsim_cycle_test name ranks cycles phases)
        add_test(NAME ${name} COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${ranks}
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_nurbs_cycles> ${MPIEXEC_POSTFLAGS}
            -nurbs_cycles ${cycles} -nurbs_steps_per_cycle ${phases} ${ARGN})
        set_tests_properties(${name} PROPERTIES TIMEOUT 600 PROCESSORS ${ranks}
            LABELS "core;rank-${ranks}" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    endfunction()
    eonsim_cycle_test(nurbs_cycles_mpi2 2 8 16 -nurbs_require_periodic true
        -nurbs_fluid_gauss 4 -nurbs_volume_tol 0.001)
    eonsim_cycle_test(nurbs_cycles_elastic_mpi2 2 2 16 -nurbs_elastic_branches true
        -nurbs_flow_frequency true -nurbs_fluid_gauss 4)
    # Unequal thickness meshes with an independently split branch axis.
    eonsim_cycle_test(nurbs_cycles_layers_mpi2 2 2 4 -nurbs_elastic_branches true
        -nurbs_flow_frequency true -nurbs_fluid_gauss 4 -nurbs_cycle_dt 0.25
        -nurbs_trunk_wall_level 1 -nurbs_panel_level 2 -nurbs_branch_axial_level 1
        -nurbs_mouth_level 1 -nurbs_solid_sweeps 2)
    eonsim_cycle_test(nurbs_cycles_mpi4 4 2 16)
    # Short pulse on the bisected junctions. Keep dt fixed. Periodicity is
    # checked separately above on the longer T=4 waveform.
    eonsim_cycle_test(nurbs_cycles_joint_mpi2 2 2 4 -nurbs_branch_level 1
        -nurbs_cycle_dt 0.25 -nurbs_fluid_gauss 4)
    if(EONSIM_VERIFY_LOCKED_RUNTIME)
        add_executable(verify_runtime tests/verify_runtime.cpp)
        target_link_libraries(verify_runtime PRIVATE PETSc::PETSc MPI::MPI_CXX)
        add_test(NAME runtime_mpi COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 2
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_runtime> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(runtime_mpi PROPERTIES TIMEOUT 30 PROCESSORS 2 LABELS "core;mpi-failure")
    endif()
    add_executable(topopt_density tests/topopt_density.cpp)
    target_link_libraries(topopt_density PRIVATE EONSim::topopt_filter)
    add_test(NAME topopt_density COMMAND topopt_density)
    set_tests_properties(topopt_density PROPERTIES LABELS "core;rank-1")
    add_executable(topopt_halo tests/topopt_halo.cpp)
    target_link_libraries(topopt_halo PRIVATE EONSim::topopt_filter)
    foreach(ranks IN ITEMS 1 2)
        add_test(NAME topopt_halo_mpi${ranks} COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${ranks}
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:topopt_halo> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(topopt_halo_mpi${ranks} PROPERTIES PROCESSORS ${ranks} LABELS "core;rank-${ranks}")
    endforeach()
    add_executable(verify_schur_vector tests/verify_schur_vector.cpp)
    target_link_libraries(verify_schur_vector PRIVATE EONSim::algebra)
    foreach(ranks IN ITEMS 1 2 4)
        add_test(NAME schur_vector_mpi${ranks} COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${ranks}
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_schur_vector> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(schur_vector_mpi${ranks} PROPERTIES TIMEOUT 60 PROCESSORS ${ranks}
            LABELS "core;mpi-failure;rank-${ranks}" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    endforeach()
    add_executable(verify_portable_solver tests/verify_portable_solver.cpp)
    target_link_libraries(verify_portable_solver PRIVATE EONSim::algebra)
    add_test(NAME portable_solver COMMAND verify_portable_solver)
    set_tests_properties(portable_solver PROPERTIES TIMEOUT 30 LABELS "core;rank-1")
    add_executable(verify_pc_plan tests/verify_pc_plan.cpp)
    target_link_libraries(verify_pc_plan PRIVATE EONSim::algebra)
    add_executable(verify_fsi_coo_tiles tests/verify_fsi_coo_tiles.cpp)
    target_link_libraries(verify_fsi_coo_tiles PRIVATE EONSim::algebra)
    add_test(NAME verify_fsi_coo_tiles COMMAND verify_fsi_coo_tiles)
    add_executable(verify_schur_wall tests/verify_schur_wall.cpp)
    target_link_libraries(verify_schur_wall PRIVATE EONSim::algebra)
    add_executable(verify_form_graph tests/verify_form_graph.cpp)
    add_executable(verify_stokes2d_element tests/verify_stokes2d_element.cpp)
    add_executable(verify_stokes2d_layout tests/verify_stokes2d_layout.cpp)
    target_link_libraries(verify_stokes2d_layout PRIVATE EONSim::core)
    add_executable(verify_reference_interface tests/verify_reference_interface.cpp)
    target_link_libraries(verify_reference_interface PRIVATE EONSim::core)
    add_executable(verify_nonmatching_output tests/verify_nonmatching_output.cpp)
    target_link_libraries(verify_nonmatching_output PRIVATE EONSim::core)
    target_link_libraries(verify_stokes2d_element PRIVATE EONSim::kernels)
    add_test(NAME stokes2d_element COMMAND verify_stokes2d_element)
    set_tests_properties(stokes2d_element PROPERTIES TIMEOUT 30 LABELS "core;rank-1")
    add_executable(verify_heat_mass3d_element tests/verify_heat_mass3d_element.cpp)
    target_link_libraries(verify_heat_mass3d_element PRIVATE EONSim::kernels)
    add_test(NAME heat_mass3d_element COMMAND verify_heat_mass3d_element)
    set_tests_properties(heat_mass3d_element PROPERTIES TIMEOUT 30 LABELS "core;rank-1")
    add_executable(verify_scalar3d_element tests/verify_scalar3d_element.cpp)
    target_link_libraries(verify_scalar3d_element PRIVATE EONSim::geometry)
    add_test(NAME scalar3d_element COMMAND verify_scalar3d_element)
    set_tests_properties(scalar3d_element PROPERTIES TIMEOUT 30 LABELS "core;rank-1")
    add_executable(verify_scalar3d_mesh tests/verify_scalar3d_mesh.cpp)
    target_link_libraries(verify_scalar3d_mesh PRIVATE EONSim::mesh)
    add_test(NAME scalar3d_mesh COMMAND verify_scalar3d_mesh
        "${CMAKE_CURRENT_SOURCE_DIR}/cases/scalar3d/hex_prism.msh" "${CMAKE_CURRENT_BINARY_DIR}/scalar3d-mesh-parts")
    set_tests_properties(scalar3d_mesh PROPERTIES TIMEOUT 30 LABELS "core;rank-1")
    add_executable(verify_sampled_output tests/verify_sampled_output.cpp)
    target_link_libraries(verify_sampled_output PRIVATE EONSim::io)
    find_package(Python3 REQUIRED COMPONENTS Interpreter)
    add_executable(verify_gpu_sell tests/verify_gpu_sell.cpp)
    target_compile_features(verify_gpu_sell PRIVATE cxx_std_17)
    target_include_directories(verify_gpu_sell PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src/algebra/linear")
    add_test(NAME gpu_sell_layout COMMAND verify_gpu_sell)
    set_tests_properties(gpu_sell_layout PROPERTIES TIMEOUT 30 LABELS "gpu;rank-1")
    set(_gpu_probe)
    set(_schur_probe)
    if(EONSIM_ENABLE_CUDA)
        add_executable(verify_gpu_spmv tests/verify_gpu_spmv.cpp)
        target_include_directories(verify_gpu_spmv PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src/algebra/linear")
        target_link_libraries(verify_gpu_spmv PRIVATE EONSim::algebra CUDA::cudart CUDA::cusparse)
        set(_schur_probe --cuda --spmv $<TARGET_FILE:verify_gpu_spmv>)
        add_executable(verify_gpu_krylov tests/verify_gpu_krylov.cpp)
        target_link_libraries(verify_gpu_krylov PRIVATE EONSim::algebra)
        add_executable(verify_gpu_volume tests/verify_gpu_volume.cpp)
        target_link_libraries(verify_gpu_volume PRIVATE EONSim::physics)
        set(_gpu_probe --probe $<TARGET_FILE:verify_gpu_krylov> --volume-probe $<TARGET_FILE:verify_gpu_volume>)
    endif()
    add_test(NAME gpu_solver_contract
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_gpu_solver.py"
            --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
            --work "${CMAKE_CURRENT_BINARY_DIR}/gpu_solver_contract" ${_gpu_probe})
    set_tests_properties(gpu_solver_contract PROPERTIES TIMEOUT 300 PROCESSORS 2
        LABELS "gpu;rank-1;rank-2" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME gpu_schur_contract
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_gpu_schur.py"
            --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
            --work "${CMAKE_CURRENT_BINARY_DIR}/gpu_schur_contract" ${_schur_probe})
    set_tests_properties(gpu_schur_contract PROPERTIES TIMEOUT 300 PROCESSORS 2
        LABELS "gpu;rank-1;rank-2" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_executable(verify_vem_element tests/verify_vem_element.cpp)
    target_link_libraries(verify_vem_element PRIVATE EONSim::geometry)
    add_test(NAME vem_element COMMAND verify_vem_element)
    add_test(NAME vem_polygon COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_vem.py"
        $<TARGET_FILE:eonsim-vem>)
    set_tests_properties(vem_element vem_polygon PROPERTIES TIMEOUT 120 LABELS "core;rank-1"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME topopt_verification COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_topopt.py" $<TARGET_FILE:eonsim> "${MPIEXEC_EXECUTABLE}")
    set_tests_properties(topopt_verification PROPERTIES TIMEOUT 180 PROCESSORS 2
        LABELS "core;rank-1;rank-2" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_executable(verify_frozen_owner_exchange tests/verify_frozen_owner_exchange.cpp)
    target_link_libraries(verify_frozen_owner_exchange PRIVATE MPI::MPI_CXX PETSc::PETSc EONSimBLAS::BLASLAPACK)
    foreach(ranks IN ITEMS 1 2 4)
        add_test(NAME frozen_owner_exchange_mpi${ranks}
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_frozen_owner_exchange.py"
            --ranks ${ranks} -- "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${ranks}
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_frozen_owner_exchange> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(frozen_owner_exchange_mpi${ranks} PROPERTIES TIMEOUT 90 PROCESSORS ${ranks}
            LABELS "core;rank-${ranks}" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    endforeach()

    add_executable(verify_vem3d_element tests/verify_vem3d_element.cpp)
    target_link_libraries(verify_vem3d_element PRIVATE EONSim::kernels)
    add_test(NAME vem3d_element COMMAND verify_vem3d_element)
    set_tests_properties(vem3d_element PROPERTIES TIMEOUT 30 LABELS "core;rank-1")
    add_test(NAME vem3d_solid COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_vem3d.py"
        --executable $<TARGET_FILE:eonsim-vem3d> --mpiexec "${MPIEXEC_EXECUTABLE}")
    set_tests_properties(vem3d_solid PROPERTIES TIMEOUT 180 PROCESSORS 4 LABELS "core;rank-1;rank-2;rank-4"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_executable(verify_vem3d_contact tests/verify_vem3d_contact.cpp)
    target_link_libraries(verify_vem3d_contact PRIVATE EONSim::kernels)
    add_test(NAME vem3d_contact COMMAND verify_vem3d_contact)
    set_tests_properties(vem3d_contact PROPERTIES TIMEOUT 30 LABELS "core;rank-1")
    add_executable(verify_vem3d_scaling tests/verify_vem3d_scaling.cpp)
    target_link_libraries(verify_vem3d_scaling PRIVATE EONSim::vem3d)
    add_test(NAME vem3d_scaling COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/vem3d/scaling.py"
        --executable $<TARGET_FILE:verify_vem3d_scaling> --mpiexec "${MPIEXEC_EXECUTABLE}"
        --ranks 1 2 4 --shape 4 4 2 --steps 3 --repeat 1 --mode strong)
    set_tests_properties(vem3d_scaling PROPERTIES TIMEOUT 120 PROCESSORS 4 LABELS "core;rank-1;rank-2;rank-4"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME vem3d_interfaces COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_vem3d_interfaces.py"
        --executable $<TARGET_FILE:eonsim-vem3d> --mpiexec "${MPIEXEC_EXECUTABLE}")
    set_tests_properties(vem3d_interfaces PROPERTIES TIMEOUT 180 PROCESSORS 4 LABELS "core;rank-1;rank-2;rank-4"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")

    add_executable(verify_scalar_hex_element tests/verify_scalar_hex_element.cpp)
    target_link_libraries(verify_scalar_hex_element PRIVATE EONSim::kernels)
    add_test(NAME scalar_hex_element COMMAND verify_scalar_hex_element)
    set_tests_properties(scalar_hex_element PROPERTIES TIMEOUT 30 LABELS "core;rank-1")
    add_executable(verify_scalar_hex_layout tests/verify_scalar_hex_layout.cpp)
    target_link_libraries(verify_scalar_hex_layout PRIVATE EONSim::core)
    foreach(ranks IN ITEMS 1 2)
        add_test(NAME scalar_hex_layout_mpi${ranks} COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${ranks}
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_scalar_hex_layout> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(scalar_hex_layout_mpi${ranks} PROPERTIES TIMEOUT 30 PROCESSORS ${ranks} LABELS "core;rank-${ranks}")
    endforeach()
    add_test(NAME scalar_hex_verification COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_scalar_hex.py"
        --exe $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --checks numerical
        --work-parent "${CMAKE_CURRENT_BINARY_DIR}/scalar-hex-verification")
    set_tests_properties(scalar_hex_verification PROPERTIES TIMEOUT 600 PROCESSORS 2 LABELS "core;rank-1;rank-2"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME fluid_lu_reuse
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_fluid_lu_reuse.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
        --work "${CMAKE_CURRENT_BINARY_DIR}/fluid_lu_reuse")
    set_tests_properties(fluid_lu_reuse PROPERTIES TIMEOUT 300 PROCESSORS 4
        LABELS "core;rank-1;rank-2;rank-4" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME fsi_stabilization_time
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_fsi_stabilization_time.py"
            --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
            --work "${CMAKE_CURRENT_BINARY_DIR}/fsi_stabilization_time")
    set_tests_properties(fsi_stabilization_time PROPERTIES TIMEOUT 300 PROCESSORS 2 LABELS "rank-1;rank-2"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME vascular_fluid
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_vascular_fluid.py"
            --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
            --work "${CMAKE_CURRENT_BINARY_DIR}/vascular_fluid")
    set_tests_properties(vascular_fluid PROPERTIES TIMEOUT 300 PROCESSORS 2 LABELS "rank-1;rank-2"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME fluid_pressure_time
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_fluid_pressure_time.py"
            --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
            --work "${CMAKE_CURRENT_BINARY_DIR}/fluid_pressure_time")
    set_tests_properties(fluid_pressure_time PROPERTIES TIMEOUT 300 PROCESSORS 4 LABELS "rank-1;rank-2;rank-4"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME fluid_stabilization_time
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_fluid_stabilization_time.py"
            --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
            --work "${CMAKE_CURRENT_BINARY_DIR}/fluid_stabilization_time")
    set_tests_properties(fluid_stabilization_time PROPERTIES TIMEOUT 180 PROCESSORS 2 LABELS "rank-1;rank-2"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME case_schema COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_case_schema.py"
        --exe $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --work-parent "${CMAKE_CURRENT_BINARY_DIR}/case-schema")
    set_tests_properties(case_schema PROPERTIES TIMEOUT 300 PROCESSORS 2 LABELS "core;rank-1;rank-2")
    add_test(NAME console_output COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_console.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --work "${CMAKE_CURRENT_BINARY_DIR}/console-output")
    set_tests_properties(console_output PROPERTIES TIMEOUT 120 PROCESSORS 2 LABELS "core;rank-1;rank-2"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME nonmatching_output COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_nonmatching_output.py"
        --executable $<TARGET_FILE:eonsim> --output-executable $<TARGET_FILE:verify_nonmatching_output>
        --mpiexec "${MPIEXEC_EXECUTABLE}" --work-parent "${CMAKE_CURRENT_BINARY_DIR}/nonmatching-output")
    set_tests_properties(nonmatching_output PROPERTIES TIMEOUT 180 PROCESSORS 2 LABELS "core;rank-1;rank-2;mpi-failure")
    add_test(NAME reference_interface COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_reference_interface.py"
        --executable $<TARGET_FILE:eonsim> --patch-executable $<TARGET_FILE:verify_reference_interface>
        --mpiexec "${MPIEXEC_EXECUTABLE}" --work-parent "${CMAKE_CURRENT_BINARY_DIR}/reference-interface")
    set_tests_properties(reference_interface PROPERTIES TIMEOUT 300 PROCESSORS 4 LABELS "core;rank-1;rank-2;rank-4")
    add_test(NAME nonmatching_fsi COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_nonmatching_fsi.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --work-parent "${CMAKE_CURRENT_BINARY_DIR}/nonmatching-fsi")
    set_tests_properties(nonmatching_fsi PROPERTIES TIMEOUT 300 PROCESSORS 2 LABELS "core;rank-1;rank-2")
    add_test(NAME stokes2d_layout COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_stokes2d.py"
        --checks edge-cases --exe $<TARGET_FILE:eonsim> --layout-executable $<TARGET_FILE:verify_stokes2d_layout>
        --mpiexec "${MPIEXEC_EXECUTABLE}" --work-parent "${CMAKE_CURRENT_BINARY_DIR}/stokes2d-layout")
    set_tests_properties(stokes2d_layout PROPERTIES TIMEOUT 90 PROCESSORS 2 LABELS "core;rank-1;rank-2")
    add_test(NAME heat_mass3d_verification COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_heat_mass3d.py" --executable $<TARGET_FILE:eonsim>
        --mpiexec "${MPIEXEC_EXECUTABLE}" --work-parent "${CMAKE_CURRENT_BINARY_DIR}/heat-mass3d-verification")
    set_tests_properties(heat_mass3d_verification PROPERTIES TIMEOUT 240 PROCESSORS 2
        LABELS "core;rank-1;rank-2;mpi-failure" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    foreach(model IN ITEMS stokes2d scalar3d)
        add_test(NAME ${model}_verification COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_${model}.py"
            --exe $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --work-parent "${CMAKE_CURRENT_BINARY_DIR}/${model}-verification")
        set_tests_properties(${model}_verification PROPERTIES TIMEOUT 300 PROCESSORS 2
            LABELS "core;rank-1;rank-2" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    endforeach()
    foreach(ranks IN ITEMS 1 2 4)
        foreach(format IN ITEMS ascii binary)
            add_test(NAME sampled_output_${format}_mpi${ranks} COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_sampled_output.py"
                --executable $<TARGET_FILE:verify_sampled_output> --mpiexec "${MPIEXEC_EXECUTABLE}"
                --ranks ${ranks} --format ${format} --work "${CMAKE_CURRENT_BINARY_DIR}/sampled_output_${format}_mpi${ranks}")
            set_tests_properties(sampled_output_${format}_mpi${ranks} PROPERTIES TIMEOUT 30 PROCESSORS ${ranks}
                LABELS "core;mpi-failure;rank-${ranks}")
        endforeach()
    endforeach()
    target_link_libraries(verify_form_graph PRIVATE EONSim::algebra)
    foreach(ranks IN ITEMS 1 2 4)
        add_test(NAME form_graph_mpi${ranks} COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${ranks}
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_form_graph> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(form_graph_mpi${ranks} PROPERTIES TIMEOUT 30 PROCESSORS ${ranks}
            LABELS "core;mpi-failure;rank-${ranks}"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    endforeach()
    foreach(verification IN ITEMS pressure_schur interface_patch field_amg monolithic_fsi_mg matrix_free added_mass_pressure fsi_level_smoother distributed_mg_layout)
        add_executable(verify_${verification} tests/verify_${verification}.cpp)
        target_link_libraries(verify_${verification} PRIVATE EONSim::algebra)
        foreach(ranks IN ITEMS 1 2 4)
            add_test(NAME ${verification}_mpi${ranks} COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${ranks}
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_${verification}> ${MPIEXEC_POSTFLAGS})
            set_tests_properties(${verification}_mpi${ranks} PROPERTIES TIMEOUT 120 PROCESSORS ${ranks}
                LABELS "core;mpi-failure;rank-${ranks}" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
        endforeach()
    endforeach()
    # Link wrapping intercepts calls from the static core only in this test executable.
    if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND NOT BUILD_SHARED_LIBS AND CMAKE_CXX_COMPILER_ID MATCHES "^(GNU|Clang)$")
        target_sources(verify_monolithic_fsi_mg PRIVATE tests/solid_return_status_fault.cpp)
        target_compile_definitions(verify_monolithic_fsi_mg PRIVATE EONSIM_TEST_SOLID_STATUS)
        target_link_options(verify_monolithic_fsi_mg PRIVATE
            "LINKER:--wrap=KSPSolve" "LINKER:--wrap=KSPGetConvergedReason" "LINKER:--wrap=VecAXPY")
        foreach(ranks IN ITEMS 2 4)
            add_test(NAME monolithic_fsi_solid_status_mpi${ranks} COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${ranks}
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_monolithic_fsi_mg> ${MPIEXEC_POSTFLAGS} -mgverify_solid_status_failure)
            set_tests_properties(monolithic_fsi_solid_status_mpi${ranks} PROPERTIES TIMEOUT 45 PROCESSORS ${ranks}
                LABELS "core;mpi-failure;rank-${ranks}" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
        endforeach()
    endif()
    add_executable(verify_fsi_pressure_operators tests/verify_fsi_pressure_operators.cpp)
    target_link_libraries(verify_fsi_pressure_operators PRIVATE EONSim::physics)
    add_test(NAME fsi_pressure_operators COMMAND $<TARGET_FILE:verify_fsi_pressure_operators>)
    set_tests_properties(fsi_pressure_operators PROPERTIES TIMEOUT 30 LABELS "core;rank-1"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME fsi_pressure_operators_mpi2 COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 2
        ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_fsi_pressure_operators> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(fsi_pressure_operators_mpi2 PROPERTIES TIMEOUT 30 PROCESSORS 2
        LABELS "core;mpi-failure;rank-2" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_executable(verify_rcr_port tests/verify_rcr_port.cpp)
    target_link_libraries(verify_rcr_port PRIVATE EONSim::algebra)
    foreach(ranks IN ITEMS 1 2 4)
        add_test(NAME pc_rcr_port_mpi${ranks} COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${ranks}
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_rcr_port> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(pc_rcr_port_mpi${ranks} PROPERTIES TIMEOUT 60 PROCESSORS ${ranks}
            LABELS "core;mpi-failure;rank-${ranks}" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    endforeach()
    foreach(ranks IN ITEMS 1 2 4)
        add_test(NAME pc_plan_mpi${ranks} COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${ranks}
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_pc_plan> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(pc_plan_mpi${ranks} PROPERTIES TIMEOUT 60 PROCESSORS ${ranks}
            LABELS "core;mpi-failure;rank-${ranks}" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
        add_test(NAME schur_wall_mpi${ranks} COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${ranks}
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_schur_wall> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(schur_wall_mpi${ranks} PROPERTIES TIMEOUT 60 PROCESSORS ${ranks}
            LABELS "core;mpi-failure;rank-${ranks}" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    endforeach()
    add_executable(verify_coo_jacobian tests/verify_coo_jacobian.cpp)
    target_link_libraries(verify_coo_jacobian PRIVATE EONSim::algebra)
    add_test(NAME coo_jacobian COMMAND verify_coo_jacobian)
    foreach(ranks IN ITEMS 2 4)
        add_test(NAME coo_jacobian_mpi${ranks} COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${ranks}
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_coo_jacobian> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(coo_jacobian_mpi${ranks} PROPERTIES PROCESSORS ${ranks})
    endforeach()
    set_tests_properties(coo_jacobian coo_jacobian_mpi2 coo_jacobian_mpi4 PROPERTIES TIMEOUT 60
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_executable(verify_block_rows tests/verify_block_rows.cpp)
    target_include_directories(verify_block_rows PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
    add_test(NAME block_rows COMMAND verify_block_rows)
    add_executable(verify_block_operators tests/verify_block_operators.cpp)
    target_link_libraries(verify_block_operators PRIVATE EONSim::algebra)
    foreach(ranks IN ITEMS 1 2)
        add_test(NAME block_operators_mpi${ranks} COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${ranks}
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_block_operators> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(block_operators_mpi${ranks} PROPERTIES TIMEOUT 60 PROCESSORS ${ranks}
            LABELS "core;rank-${ranks}" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    endforeach()
    foreach(format IN ITEMS bsr vbr)
        set(block_args -eon_matrix_format ${format})
        if(format STREQUAL "bsr")
            list(APPEND block_args -eon_block_size 2)
        endif()
        add_test(NAME coo_${format}_mpi2 COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 2
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_coo_jacobian> ${MPIEXEC_POSTFLAGS}
            ${block_args} -ksp_type fgmres -pc_type jacobi -ksp_rtol 1e-12 -nonlinear_reuse)
        set_tests_properties(coo_${format}_mpi2 PROPERTIES TIMEOUT 60 PROCESSORS 2
            LABELS "core;rank-2" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    endforeach()
    add_executable(verify_linear_lifetime tests/verify_linear_lifetime.cpp)
    target_link_libraries(verify_linear_lifetime PRIVATE EONSim::algebra)
    add_test(NAME linear_lifetime COMMAND verify_linear_lifetime)
    add_test(NAME linear_lifetime_mpi COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 2
        ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_linear_lifetime> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(linear_lifetime linear_lifetime_mpi PROPERTIES TIMEOUT 60
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_executable(verify_solver_failures tests/verify_solver_failures.cpp)
    target_link_libraries(verify_solver_failures PRIVATE EONSim::algebra)
    add_test(NAME solver_failures COMMAND verify_solver_failures)
    add_test(NAME solver_failures_mpi COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 2
        ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_solver_failures> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(solver_failures solver_failures_mpi PROPERTIES TIMEOUT 60
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_executable(verify_checkpoint tests/verify_checkpoint.cpp)
    target_link_libraries(verify_checkpoint PRIVATE EONSim::io EONSim::mesh)
    add_test(NAME checkpoint_publication COMMAND verify_checkpoint "${CMAKE_CURRENT_BINARY_DIR}/checkpoint_publication")
    add_test(NAME checkpoint_publication_mpi COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 2
        ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_checkpoint> ${MPIEXEC_POSTFLAGS} "${CMAKE_CURRENT_BINARY_DIR}/checkpoint_publication_mpi")
    set_tests_properties(checkpoint_publication checkpoint_publication_mpi PROPERTIES TIMEOUT 60
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_executable(verify_nonlinear_acceptance tests/verify_nonlinear_acceptance.cpp)
    target_link_libraries(verify_nonlinear_acceptance PRIVATE EONSim::algebra)
    add_test(NAME nonlinear_acceptance COMMAND verify_nonlinear_acceptance)
    add_test(NAME nonlinear_acceptance_mpi COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 2
        ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_nonlinear_acceptance> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(nonlinear_acceptance nonlinear_acceptance_mpi PROPERTIES TIMEOUT 60
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_executable(verify_ghost_overlap tests/verify_ghost_overlap.cpp)
    target_link_libraries(verify_ghost_overlap PRIVATE EONSim::algebra)
    add_executable(verify_adaptive_pc tests/verify_adaptive_pc.cpp)
    target_link_libraries(verify_adaptive_pc PRIVATE EONSim::algebra)
    foreach(ranks IN ITEMS 1 2 4)
        foreach(check IN ITEMS ghost_overlap adaptive_pc)
            add_test(NAME ${check}_mpi${ranks} COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${ranks}
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_${check}> ${MPIEXEC_POSTFLAGS})
            set_tests_properties(${check}_mpi${ranks} PROPERTIES TIMEOUT 60 PROCESSORS ${ranks}
                ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
        endforeach()
    endforeach()
    add_executable(verify_parallel_hdf5 tests/verify_parallel_hdf5.cpp)
    target_link_libraries(verify_parallel_hdf5 PRIVATE EONSim::io EONSimHDF5)
    add_test(NAME parallel_hdf5 COMMAND verify_parallel_hdf5 "${CMAKE_CURRENT_BINARY_DIR}/parallel_hdf5")
    add_test(NAME parallel_hdf5_mpi COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 2
        ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_parallel_hdf5> ${MPIEXEC_POSTFLAGS} "${CMAKE_CURRENT_BINARY_DIR}/parallel_hdf5_mpi")
    set_tests_properties(parallel_hdf5 parallel_hdf5_mpi PROPERTIES TIMEOUT 60
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_executable(verify_boundary_geometry tests/verify_boundary_geometry.cpp)
    target_link_libraries(verify_boundary_geometry PRIVATE EONSim::geometry)
    add_test(NAME boundary_geometry COMMAND verify_boundary_geometry)
    find_package(Python3 REQUIRED COMPONENTS Interpreter)
    add_test(NAME portable_profiles COMMAND "${Python3_EXECUTABLE}" -B
             "${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/portable/test_profiles.py")
    set_tests_properties(portable_profiles PROPERTIES TIMEOUT 30 LABELS "core;rank-1")
    add_test(NAME scalar_p2_verification COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_scalar_p2.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --work "${CMAKE_CURRENT_BINARY_DIR}/scalar-p2")
    set_tests_properties(scalar_p2_verification PROPERTIES TIMEOUT 240 PROCESSORS 2 LABELS "core;rank-2"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    foreach(check IN ITEMS time restart failure)
        add_test(NAME scalar_p2_${check} COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_scalar_p2_time.py"
            --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --work "${CMAKE_CURRENT_BINARY_DIR}/scalar-p2-${check}" --checks ${check})
        set_tests_properties(scalar_p2_${check} PROPERTIES TIMEOUT 240 PROCESSORS 2 LABELS "core;rank-2"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    endforeach()
    foreach(check IN ITEMS space restart failure)
        add_test(NAME scalar_materials_${check} COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_scalar_materials.py"
            --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --work "${CMAKE_CURRENT_BINARY_DIR}/scalar-materials-${check}" --checks ${check})
        set_tests_properties(scalar_materials_${check} PROPERTIES TIMEOUT 300 PROCESSORS 2 LABELS "core;rank-1;rank-2"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    endforeach()
    add_test(NAME scalar_assembly COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_scalar_assembly.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --work "${CMAKE_CURRENT_BINARY_DIR}/scalar-assembly")
    set_tests_properties(scalar_assembly PROPERTIES TIMEOUT 300 PROCESSORS 2 LABELS "core;mpi-failure;rank-2"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    foreach(check IN ITEMS scalar_capacity scalar_capacity_restart scalar_reaction scalar_reaction_restart
                           scalar_affine_capacity scalar_affine_capacity_restart
                           scalar_affine_reaction scalar_affine_reaction_restart
                           scalar_affine_diffusion scalar_affine_diffusion_restart
                           scalar_affine_robin scalar_affine_robin_restart
                           scalar_cubic_data scalar_cubic_data_restart
                           scalar_source_regions scalar_source_regions_restart
                           scalar_time_series scalar_time_series_restart
                           scalar_time_reaction scalar_time_reaction_restart
                           scalar_time_robin scalar_time_robin_restart)
        set(work_option --work)
        if(check MATCHES "^scalar_time_robin")
            set(work_option --work-parent)
        endif()
        add_test(NAME ${check} COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_${check}.py"
            --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" ${work_option} "${CMAKE_CURRENT_BINARY_DIR}/${check}")
        set_tests_properties(${check} PROPERTIES TIMEOUT 300 PROCESSORS 2 LABELS "core;rank-1;rank-2"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    endforeach()
    add_executable(verify_scalar_time_series tests/verify_scalar_time_series.cpp)
    target_link_libraries(verify_scalar_time_series PRIVATE EONSim::config)
    add_test(NAME scalar_time_series_oracles COMMAND verify_scalar_time_series)
    set_tests_properties(scalar_time_series_oracles PROPERTIES TIMEOUT 30 LABELS "core;rank-1")
    add_executable(verify_p2_space tests/verify_p2_space.cpp)
    target_link_libraries(verify_p2_space PRIVATE EONSim::geometry)
    add_test(NAME p2_space_oracles COMMAND verify_p2_space)
    add_executable(verify_tri_p2 tests/verify_tri_p2.cpp)
    target_include_directories(verify_tri_p2 PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
    add_test(NAME tri_p2_oracles COMMAND verify_tri_p2)
    set_tests_properties(tri_p2_oracles PROPERTIES LABELS "core;rank-1")
    add_executable(verify_scalar_operators tests/verify_scalar_operators.cpp)
    target_link_libraries(verify_scalar_operators PRIVATE EONSim::kernels)
    add_test(NAME scalar_operator_oracles COMMAND verify_scalar_operators)
    set_tests_properties(scalar_operator_oracles PROPERTIES TIMEOUT 30 LABELS "core;rank-1")
    add_executable(verify_scalar_space tests/verify_scalar_space.cpp)
    target_link_libraries(verify_scalar_space PRIVATE EONSim::fem)
    add_test(NAME scalar_space_oracles COMMAND verify_scalar_space)
    add_test(NAME scalar_space_oracles_mpi2 COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 2
        ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_scalar_space> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(scalar_space_oracles PROPERTIES TIMEOUT 30 LABELS "core;rank-1")
    set_tests_properties(scalar_space_oracles_mpi2 PROPERTIES TIMEOUT 30 PROCESSORS 2 LABELS "core;rank-2")
    set_tests_properties(scalar_operator_oracles scalar_space_oracles scalar_space_oracles_mpi2 PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_executable(verify_element2d tests/verify_element2d.cpp)
    target_link_libraries(verify_element2d PRIVATE EONSim::geometry)
    add_test(NAME element2d_oracles COMMAND verify_element2d)
    set_tests_properties(element2d_oracles PROPERTIES LABELS "core;rank-1")
    add_executable(verify_quadrature tests/verify_quadrature.cpp)
    target_link_libraries(verify_quadrature PRIVATE EONSim::geometry)
    add_test(NAME quadrature_moments COMMAND verify_quadrature)
    add_executable(verify_hyperelastic_element tests/verify_hyperelastic_element.cpp)
    target_link_libraries(verify_hyperelastic_element PRIVATE EONSim::kernels)
    add_test(NAME hyperelastic_element_jacobian COMMAND verify_hyperelastic_element)
    add_executable(verify_fsi_diagnostics tests/verify_fsi_diagnostics.cpp)
    target_link_libraries(verify_fsi_diagnostics PRIVATE EONSim::physics)
    add_test(NAME fsi_diagnostics COMMAND verify_fsi_diagnostics)
    add_test(NAME fsi_diagnostics_mpi COMMAND "${MPIEXEC_EXECUTABLE}" -n 2 $<TARGET_FILE:verify_fsi_diagnostics>)
    set_tests_properties(fsi_diagnostics fsi_diagnostics_mpi PROPERTIES TIMEOUT 60)
    add_test(NAME fsi_periodic COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_fsi_periodic.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --work "${CMAKE_CURRENT_BINARY_DIR}/fsi_periodic")
    set_tests_properties(fsi_periodic PROPERTIES TIMEOUT 600 PROCESSORS 4
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1" LABELS "rank-1;rank-2;rank-4")
    foreach(group IN ITEMS tube tube_wall_support tube_rcr tube_rcr_response)
        add_test(NAME fsi_${group} COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_fsi_tube.py"
            --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
            --work "${CMAKE_CURRENT_BINARY_DIR}/fsi_${group}" --group ${group})
    endforeach()
    set_tests_properties(fsi_tube fsi_tube_wall_support fsi_tube_rcr fsi_tube_rcr_response PROPERTIES
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    set_tests_properties(fsi_tube fsi_tube_wall_support fsi_tube_rcr PROPERTIES PROCESSORS 4 LABELS "rank-1;rank-2;rank-4")
    set_tests_properties(fsi_tube_rcr_response PROPERTIES PROCESSORS 2 LABELS "rank-1;rank-2")
    # Includes the complete-fluid structural Schur's 32-step trajectories and
    # interleaved timing samples, in addition to the original tube acceptance.
    set_tests_properties(fsi_tube PROPERTIES TIMEOUT 1200)
    set_tests_properties(fsi_tube_wall_support fsi_tube_rcr fsi_tube_rcr_response PROPERTIES TIMEOUT 300)
    add_test(NAME fsi_block_efficiency
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_fsi_block_efficiency.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
        --work "${CMAKE_CURRENT_BINARY_DIR}/fsi_block_efficiency" --stage quick)
    set_tests_properties(fsi_block_efficiency PROPERTIES TIMEOUT 600 PROCESSORS 2 LABELS "rank-1;rank-2"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME fsi_flow COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_fsi_flow.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --work "${CMAKE_CURRENT_BINARY_DIR}/fsi_flow")
    set_tests_properties(fsi_flow PROPERTIES TIMEOUT 600 PROCESSORS 2
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1" LABELS "rank-1;rank-2")
    add_test(NAME fsi_branched_rcr COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_branched_fsi.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --work "${CMAKE_CURRENT_BINARY_DIR}/fsi_branched_rcr")
    add_test(NAME fsi_curved_inlet COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_curved_fsi.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --mesh 8 1 3 --ranks 2 --steps 3
        --work "${CMAKE_CURRENT_BINARY_DIR}/fsi_curved_inlet")
    add_test(NAME fsi_sampled_inlet COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_curved_fsi.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --mesh 8 1 3 --ranks 2 --sampled
        --work "${CMAKE_CURRENT_BINARY_DIR}/fsi_sampled_inlet")
    add_test(NAME fsi_metric_stabilization COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_fsi_metric.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --work "${CMAKE_CURRENT_BINARY_DIR}/fsi_metric")
    add_test(NAME fsi_moving_plane_rcr COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_fsi_moving_port.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --work "${CMAKE_CURRENT_BINARY_DIR}/fsi_moving_plane_rcr")
    add_test(NAME rcr_port_fsi COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_rcr_port_fsi.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --work "${CMAKE_CURRENT_BINARY_DIR}/rcr_port_fsi")
    add_test(NAME advanced_fsi_pc COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_fsi_advanced_pc.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --work "${CMAKE_CURRENT_BINARY_DIR}/advanced_fsi_pc")
    set_tests_properties(advanced_fsi_pc PROPERTIES TIMEOUT 900 PROCESSORS 2 LABELS "core;rank-1;rank-2"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME monolithic_fsi_physical COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_fsi_multigrid.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --work "${CMAKE_CURRENT_BINARY_DIR}/monolithic_fsi_physical")
    set_tests_properties(monolithic_fsi_physical PROPERTIES TIMEOUT 1200 PROCESSORS 2 LABELS "core;rank-1;rank-2"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    set_tests_properties(rcr_port_fsi PROPERTIES TIMEOUT 600 PROCESSORS 2 LABELS "core;rank-1;rank-2"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME fsi_reservoir_pressure COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_fsi_reservoir.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --work "${CMAKE_CURRENT_BINARY_DIR}/fsi_reservoir_pressure")
    set_tests_properties(fsi_branched_rcr fsi_curved_inlet fsi_sampled_inlet fsi_metric_stabilization fsi_moving_plane_rcr fsi_reservoir_pressure PROPERTIES TIMEOUT 600 PROCESSORS 2
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1" LABELS "rank-1;rank-2")
    add_test(NAME fsi_inlet COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_fsi_inlet.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --work "${CMAKE_CURRENT_BINARY_DIR}/fsi_inlet")
    set_tests_properties(fsi_inlet PROPERTIES TIMEOUT 600 PROCESSORS 2
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_executable(verify_svfsi_grad_div tests/verify_svfsi_grad_div.cpp)
    target_link_libraries(verify_svfsi_grad_div PRIVATE eonsim_core)
    add_test(NAME fsi_svfsi_grad_div COMMAND verify_svfsi_grad_div
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/svfsi_grad_div_lumen.tet"
        "${CMAKE_CURRENT_SOURCE_DIR}/cases/fsi/official_pipe3d_comparison.yaml")
    set_tests_properties(fsi_svfsi_grad_div PROPERTIES TIMEOUT 60 LABELS "core;rank-1")
    add_test(NAME fsi_joined_materials
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/check_fsi_inclusion.py" $<TARGET_FILE:eonsim>)
    set_tests_properties(fsi_joined_materials PROPERTIES TIMEOUT 300 LABELS "core;rank-1")
    add_executable(verify_fsi_element tests/verify_fsi_element.cpp)
    target_link_libraries(verify_fsi_element PRIVATE EONSim::physics)
    add_test(NAME fsi_element_jacobian COMMAND verify_fsi_element)
    add_executable(verify_fsi_mapped tests/verify_fsi_mapped.cpp)
    target_link_libraries(verify_fsi_mapped PRIVATE EONSim::physics)
    add_executable(benchmark_fsi_mapped EXCLUDE_FROM_ALL benchmarks/kernels/benchmark_fsi_mapped.cpp)
    target_link_libraries(benchmark_fsi_mapped PRIVATE EONSim::physics)
    add_test(NAME fsi_mapped_jacobian COMMAND verify_fsi_mapped)
    set_tests_properties(fsi_mapped_jacobian PROPERTIES TIMEOUT 60 LABELS "core;rank-1")
    add_executable(verify_arnoldi_simd tests/verify_arnoldi_simd.cpp)
    target_link_libraries(verify_arnoldi_simd PRIVATE eonsim_build_options)
    add_test(NAME arnoldi_simd COMMAND verify_arnoldi_simd)
    set_tests_properties(arnoldi_simd PROPERTIES LABELS "core;rank-1")
    add_executable(verify_nest_simd tests/verify_nest_simd.cpp)
    target_link_libraries(verify_nest_simd PRIVATE EONSim::algebra)
    add_test(NAME nest_simd COMMAND verify_nest_simd)
    set_tests_properties(nest_simd PROPERTIES LABELS "core;rank-1")
    foreach(name IN ITEMS pressure_low_order pressure_gmg velocity_block_ilu ale_components)
        add_executable(verify_${name} tests/verify_${name}.cpp)
        target_link_libraries(verify_${name} PRIVATE EONSim::algebra)
        foreach(ranks IN ITEMS 1 2 4)
            add_test(NAME ${name}_mpi${ranks} COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${ranks}
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_${name}> ${MPIEXEC_POSTFLAGS})
            set_tests_properties(${name}_mpi${ranks} PROPERTIES TIMEOUT 60 PROCESSORS ${ranks}
                LABELS "core;rank-${ranks}" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
        endforeach()
    endforeach()
    add_executable(verify_bipn_product tests/verify_bipn_product.cpp)
    target_link_libraries(verify_bipn_product PRIVATE EONSim::algebra)
    foreach(ranks IN ITEMS 1 2 4)
        add_test(NAME bipn_product_mpi${ranks} COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${ranks}
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:verify_bipn_product> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(bipn_product_mpi${ranks} PROPERTIES TIMEOUT 60 PROCESSORS ${ranks}
            LABELS "core;mpi-failure;rank-${ranks}" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    endforeach()
    add_executable(verify_time_integration tests/verify_time_integration.cpp)
    target_link_libraries(verify_time_integration PRIVATE EONSim::config eonsim_runtime)
    add_test(NAME time_integration COMMAND verify_time_integration)
    set_tests_properties(time_integration PROPERTIES LABELS "core;rank-1")
    add_executable(verify_thermoelastic_element tests/verify_thermoelastic_element.cpp)
    target_link_libraries(verify_thermoelastic_element PRIVATE EONSim::kernels)
    add_test(NAME thermoelastic_element COMMAND verify_thermoelastic_element)
    add_executable(verify_thermoelastic_config tests/verify_thermoelastic_config.cpp)
    target_link_libraries(verify_thermoelastic_config PRIVATE EONSim::config)
    add_test(NAME thermoelastic_config COMMAND verify_thermoelastic_config)
    set_tests_properties(thermoelastic_element thermoelastic_config PROPERTIES LABELS "core;rank-1")
    add_executable(verify_solid_element tests/verify_solid_element.cpp)
    target_link_libraries(verify_solid_element PRIVATE EONSim::kernels)
    add_test(NAME solid_element_jacobian COMMAND verify_solid_element)
    add_executable(verify_flow_heat_element tests/verify_flow_heat_element.cpp)
    target_link_libraries(verify_flow_heat_element PRIVATE EONSim::geometry)
    add_test(NAME flow_heat_element COMMAND verify_flow_heat_element)
    set_tests_properties(flow_heat_element PROPERTIES TIMEOUT 30 LABELS "core;rank-1")
    add_executable(verify_fixed_ale_flow tests/verify_fixed_ale_flow.cpp)
    target_link_libraries(verify_fixed_ale_flow PRIVATE EONSim::kernels EONSim::config)
    add_test(NAME fixed_ale_flow COMMAND verify_fixed_ale_flow)
    set_tests_properties(fixed_ale_flow PROPERTIES LABELS "core;rank-1")
    add_executable(verify_fluid_element tests/verify_fluid_element.cpp)
    target_link_libraries(verify_fluid_element PRIVATE EONSim::kernels)
    add_test(NAME fluid_element_jacobian COMMAND verify_fluid_element)
    foreach(model IN ITEMS fluid solid)
        add_executable(verify_hex_${model}_element tests/verify_hex_${model}_element.cpp)
        target_link_libraries(verify_hex_${model}_element PRIVATE EONSim::kernels)
        add_test(NAME hex_${model}_element_jacobian COMMAND verify_hex_${model}_element)
        set_tests_properties(hex_${model}_element_jacobian PROPERTIES TIMEOUT 30 LABELS "core;rank-1")
    endforeach()
    foreach(suite IN ITEMS hex_mechanics hex_boundary hex_pipe generic_fluid generic_solid generic_ale generic_poisson thermoelastic flow_heat)
        add_test(NAME ${suite}_verification
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_${suite}.py"
            --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
            --work-parent "${CMAKE_CURRENT_BINARY_DIR}/${suite}_verification")
        set_tests_properties(${suite}_verification PROPERTIES TIMEOUT 240 PROCESSORS 2
            LABELS "core;rank-1;rank-2" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    endforeach()
    find_package(Python3 REQUIRED COMPONENTS Interpreter)
    add_test(NAME layout_policy_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_layout_policy.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
        --work "${CMAKE_CURRENT_BINARY_DIR}/layout_policy_verification")
    set_tests_properties(layout_policy_verification PROPERTIES TIMEOUT 120 PROCESSORS 2 LABELS "core;rank-1;rank-2"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME mesh_import_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_mesh_import.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
        --work "${CMAKE_CURRENT_BINARY_DIR}/mesh_import_verification")
    set_tests_properties(mesh_import_verification PROPERTIES TIMEOUT 120 PROCESSORS 4 LABELS "core;rank-1;rank-2;rank-4"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    foreach(check space time failure)
        add_test(NAME scalar2d_${check}
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_scalar2d.py"
            --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --checks ${check}
            --work "${CMAKE_CURRENT_BINARY_DIR}/scalar2d_${check}")
        set_tests_properties(scalar2d_${check} PROPERTIES TIMEOUT 300 PROCESSORS 4 LABELS "core;rank-1;rank-2;rank-4"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    endforeach()
    add_test(NAME fluid_alpha_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_fluid_time.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --alpha
        --work "${CMAKE_CURRENT_BINARY_DIR}/fluid_alpha_verification")
    add_test(NAME solid_alpha_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_solid_time.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --alpha
        --work "${CMAKE_CURRENT_BINARY_DIR}/solid_alpha_verification")
    set_tests_properties(fluid_alpha_verification solid_alpha_verification PROPERTIES TIMEOUT 300 PROCESSORS 4 LABELS "core;rank-1;rank-2;rank-4"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME ale_time_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_ale_time.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
        --work "${CMAKE_CURRENT_BINARY_DIR}/ale_time_verification")
    add_test(NAME ale_alpha_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_ale_time.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --alpha
        --work "${CMAKE_CURRENT_BINARY_DIR}/ale_alpha_verification")
    foreach(check state convergence)
        add_test(NAME fsi_pressure_${check}
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_fsi_pressure.py"
            --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --checks ${check}
            --work "${CMAKE_CURRENT_BINARY_DIR}/fsi_pressure_${check}")
        set_tests_properties(fsi_pressure_${check} PROPERTIES TIMEOUT 1200 PROCESSORS 2
            LABELS "core;rank-1;rank-2" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    endforeach()
    add_test(NAME fsi_svfsi_time_integration
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_fsi_svfsi_time.py"
        --executable $<TARGET_FILE:eonsim> --work "${CMAKE_CURRENT_BINARY_DIR}/fsi_svfsi_time_integration")
    set_tests_properties(fsi_svfsi_time_integration PROPERTIES TIMEOUT 180 LABELS "core;rank-1"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME fsi_alpha_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_fsi_time.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --alpha
        --work "${CMAKE_CURRENT_BINARY_DIR}/fsi_alpha_verification")
    add_test(NAME domains_alpha_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_domains.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --scheme generalized_alpha
        --work "${CMAKE_CURRENT_BINARY_DIR}/domains_alpha_verification")
    set_tests_properties(ale_alpha_verification domains_alpha_verification PROPERTIES TIMEOUT 300 PROCESSORS 4 LABELS "core;rank-1;rank-2;rank-4"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    set_tests_properties(fsi_alpha_verification PROPERTIES TIMEOUT 600 PROCESSORS 4 LABELS "core;rank-1;rank-2;rank-4"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME fsi_time_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_fsi_time.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
        --work "${CMAKE_CURRENT_BINARY_DIR}/fsi_time_verification")
    add_test(NAME domains_bdf2_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_domains.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --scheme bdf2
        --work "${CMAKE_CURRENT_BINARY_DIR}/domains_bdf2_verification")
    set_tests_properties(ale_time_verification domains_bdf2_verification PROPERTIES TIMEOUT 300 PROCESSORS 4 LABELS "core;rank-1;rank-2;rank-4"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    set_tests_properties(fsi_time_verification PROPERTIES TIMEOUT 600 PROCESSORS 4 LABELS "core;rank-1;rank-2;rank-4"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME solid_time_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_solid_time.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
        --work "${CMAKE_CURRENT_BINARY_DIR}/solid_time_verification")
    set_tests_properties(solid_time_verification PROPERTIES TIMEOUT 300 PROCESSORS 4 LABELS "core;rank-1;rank-2;rank-4"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME fluid_time_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_fluid_time.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
        --work "${CMAKE_CURRENT_BINARY_DIR}/fluid_time_verification")
    set_tests_properties(fluid_time_verification PROPERTIES TIMEOUT 300 PROCESSORS 4 LABELS "core;rank-1;rank-2;rank-4"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME fluid_coo_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_fluid_coo.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
        --work "${CMAKE_CURRENT_BINARY_DIR}/fluid_coo_verification")
    set_tests_properties(fluid_coo_verification PROPERTIES TIMEOUT 300 PROCESSORS 4
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    set(EONSIM_FSI_TEST_THREADS 1)
    set(EONSIM_FSI_TEST_PROCESSORS 2)
    if(EONSIM_ENABLE_OPENMP AND OpenMP_CXX_FOUND)
        set(EONSIM_FSI_TEST_THREADS 2)
        set(EONSIM_FSI_TEST_PROCESSORS 4)
    endif()
    add_test(NAME fsi_volume_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_fsi_volumes.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
        --work "${CMAKE_CURRENT_BINARY_DIR}/fsi_volume_verification" --threads "${EONSIM_FSI_TEST_THREADS}")
    set_tests_properties(fsi_volume_verification PROPERTIES TIMEOUT 360 PROCESSORS ${EONSIM_FSI_TEST_PROCESSORS}
        LABELS "rank-1;rank-2" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME fsi_coo_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_fsi_coo.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
        --work "${CMAKE_CURRENT_BINARY_DIR}/fsi_coo_verification" --threads "${EONSIM_FSI_TEST_THREADS}" --overlap)
    set_tests_properties(fsi_coo_verification PROPERTIES TIMEOUT 600 PROCESSORS ${EONSIM_FSI_TEST_PROCESSORS} LABELS "rank-1;rank-2"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME profile_log_validation
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_profile_validation.py")
    set_tests_properties(profile_log_validation PROPERTIES TIMEOUT 30)
    add_test(NAME fluid_element_report
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_fluid_element_report.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
        --work "${CMAKE_CURRENT_BINARY_DIR}/fluid_element_report" --threads "${EONSIM_FSI_TEST_THREADS}")
    set_tests_properties(fluid_element_report PROPERTIES TIMEOUT 120 PROCESSORS ${EONSIM_FSI_TEST_PROCESSORS}
        ENVIRONMENT "OMP_NUM_THREADS=1;OMP_DYNAMIC=FALSE;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME pc_recipe_retry
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_time_retry.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --recipe hybrid
        --work "${CMAKE_CURRENT_BINARY_DIR}/pc_recipe_retry")
    set_tests_properties(pc_recipe_retry PROPERTIES TIMEOUT 300 PROCESSORS 2 LABELS "core;rank-1;rank-2"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME pc_added_mass_retry
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_time_retry.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --recipe added_mass
        --work "${CMAKE_CURRENT_BINARY_DIR}/pc_added_mass_retry")
    add_test(NAME pc_added_mass_nodal_retry
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_time_retry.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}" --recipe added_mass
        --structure-approx nodal --work "${CMAKE_CURRENT_BINARY_DIR}/pc_added_mass_nodal_retry")
    add_test(NAME pc_twolevel_retry
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_time_retry.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
        --recipe hybrid --velocity-solver twolevel --work "${CMAKE_CURRENT_BINARY_DIR}/pc_twolevel_retry")
    set_tests_properties(pc_added_mass_retry pc_added_mass_nodal_retry pc_twolevel_retry PROPERTIES
        TIMEOUT 300 PROCESSORS 2 LABELS "core;rank-1;rank-2"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME pc_recipe_restart
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_pc_restart.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
        --work "${CMAKE_CURRENT_BINARY_DIR}/pc_recipe_restart")
    set_tests_properties(pc_recipe_restart PROPERTIES TIMEOUT 300 PROCESSORS 4 LABELS "core;rank-1;rank-2;rank-4"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    foreach(recipe IN ITEMS physics quantity hybrid)
        add_test(NAME pc_recipe_${recipe}
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_schur.py"
            --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
            --recipe ${recipe} --work "${CMAKE_CURRENT_BINARY_DIR}/pc_recipe_${recipe}")
        set_tests_properties(pc_recipe_${recipe} PROPERTIES TIMEOUT 300 PROCESSORS 4
            LABELS "core;rank-1;rank-2;rank-4" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    endforeach()
    add_test(NAME schur_vector_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_schur_vector.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
        --work "${CMAKE_CURRENT_BINARY_DIR}/schur_vector_verification")
    set_tests_properties(schur_vector_verification PROPERTIES TIMEOUT 300 PROCESSORS 4
        LABELS "core;rank-1;rank-2;rank-4" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME schur_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_schur.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
        --work "${CMAKE_CURRENT_BINARY_DIR}/schur_verification")
    set_tests_properties(schur_verification PROPERTIES TIMEOUT 300 PROCESSORS 4
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME time_retry_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_time_retry.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
        --work "${CMAKE_CURRENT_BINARY_DIR}/time_retry_verification")
    set_tests_properties(time_retry_verification PROPERTIES TIMEOUT 300 ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME domains_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_domains.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
        --work "${CMAKE_CURRENT_BINARY_DIR}/domains_verification")
    set_tests_properties(domains_verification PROPERTIES TIMEOUT 240 ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME regions_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_regions.py"
        --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
        --work "${CMAKE_CURRENT_BINARY_DIR}/regions_verification")
    set_tests_properties(regions_verification PROPERTIES TIMEOUT 180 ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME tagged_fluid_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_tagged_fluid.py"
            --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
            --work "${CMAKE_CURRENT_BINARY_DIR}/tagged_fluid_verification")
    set_tests_properties(tagged_fluid_verification PROPERTIES TIMEOUT 180
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME rigid_tube_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/scripts/study_rigid_tube.py"
            --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
            --work "${CMAKE_CURRENT_BINARY_DIR}/rigid_tube_verification")
    set_tests_properties(rigid_tube_verification PROPERTIES TIMEOUT 300 PROCESSORS 2 LABELS "rank-1;rank-2"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME womersley_flow
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_womersley.py"
            --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
            --work "${CMAKE_CURRENT_BINARY_DIR}/womersley_flow")
    set_tests_properties(womersley_flow PROPERTIES TIMEOUT 180 PROCESSORS 2 LABELS "rank-1;rank-2"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME restart_block_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_restart.py"
            --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
            --root "${CMAKE_CURRENT_SOURCE_DIR}" --work "${CMAKE_CURRENT_BINARY_DIR}/restart_verification")
    set_tests_properties(restart_block_verification PROPERTIES TIMEOUT 300 PROCESSORS 4
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME hyperelastic_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_hyperelastic.py"
            --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
            --root "${CMAKE_CURRENT_SOURCE_DIR}" --work "${CMAKE_CURRENT_BINARY_DIR}/hyperelastic_verification")
    set_tests_properties(hyperelastic_verification PROPERTIES TIMEOUT 300
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME elastic_fsi_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_elastic_fsi.py"
            --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
            --case "${CMAKE_CURRENT_SOURCE_DIR}/cases/fsi/elastic.yaml"
            --work "${CMAKE_CURRENT_BINARY_DIR}/elastic_fsi_verification")
    set_tests_properties(elastic_fsi_verification PROPERTIES TIMEOUT 240
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME rigid_fsi_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_fsi.py"
            --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
            --case "${CMAKE_CURRENT_SOURCE_DIR}/cases/fsi/rigid.yaml"
            --work "${CMAKE_CURRENT_BINARY_DIR}/fsi_verification")
    set_tests_properties(rigid_fsi_verification PROPERTIES TIMEOUT 240
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME motion_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_motion.py"
            --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
            --case "${CMAKE_CURRENT_SOURCE_DIR}/cases/motion"
            --work "${CMAKE_CURRENT_BINARY_DIR}/motion_verification")
    set_tests_properties(motion_verification PROPERTIES TIMEOUT 120
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME solid_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_solid.py"
            --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
            --case "${CMAKE_CURRENT_SOURCE_DIR}/cases/solid"
            --work "${CMAKE_CURRENT_BINARY_DIR}/solid_verification")
    set_tests_properties(solid_verification PROPERTIES TIMEOUT 180
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME lame_wall
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_lame_wall.py"
            --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
            --work "${CMAKE_CURRENT_BINARY_DIR}/lame_wall")
    set_tests_properties(lame_wall PROPERTIES TIMEOUT 180 PROCESSORS 2 LABELS "core;rank-1;rank-2"
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME fluid_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_fluid.py"
            --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
            --work "${CMAKE_CURRENT_BINARY_DIR}/fluid_verification")
    set_tests_properties(fluid_verification PROPERTIES TIMEOUT 180
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME poisson_verification
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_poisson.py"
            --executable $<TARGET_FILE:eonsim>
            --case "${CMAKE_CURRENT_SOURCE_DIR}/cases/poisson/case.yaml"
            --work "${CMAKE_CURRENT_BINARY_DIR}/verification")
    set_tests_properties(poisson_verification PROPERTIES
        TIMEOUT 90 ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_test(NAME poisson_parallel
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_parallel.py"
            --executable $<TARGET_FILE:eonsim> --mpiexec "${MPIEXEC_EXECUTABLE}"
            --case "${CMAKE_CURRENT_SOURCE_DIR}/cases/poisson/case.yaml"
            --work "${CMAKE_CURRENT_BINARY_DIR}/parallel_verification")
    set_tests_properties(poisson_parallel PROPERTIES
        TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
    add_executable(verify_meshopt_kernels tests/verify_meshopt_kernels.cpp)
    target_link_libraries(verify_meshopt_kernels PRIVATE EONSim::meshopt_kernels)
    add_test(NAME meshopt_kernels COMMAND verify_meshopt_kernels)
    set_tests_properties(meshopt_kernels PROPERTIES LABELS "core;rank-1")
    add_executable(verify_meshopt_extension tests/verify_meshopt_extension.cpp)
    target_link_libraries(verify_meshopt_extension PRIVATE EONSim::meshopt)
    foreach(ranks 1 2)
        add_test(NAME meshopt_extension_mpi${ranks} COMMAND "${MPIEXEC_EXECUTABLE}" -n ${ranks}
            $<TARGET_FILE:verify_meshopt_extension> "${CMAKE_CURRENT_SOURCE_DIR}/cases/poisson/cube.msh"
            "${CMAKE_CURRENT_BINARY_DIR}/meshopt_partition_${ranks}")
        set_tests_properties(meshopt_extension_mpi${ranks} PROPERTIES TIMEOUT 60 PROCESSORS ${ranks} LABELS "core;rank-${ranks}")
    endforeach()
    add_executable(verify_meshopt_hex tests/verify_meshopt_hex.cpp)
    target_link_libraries(verify_meshopt_hex PRIVATE EONSim::meshopt)
    add_test(NAME meshopt_curved_hex COMMAND verify_meshopt_hex)
    set_tests_properties(meshopt_curved_hex PROPERTIES TIMEOUT 120 LABELS "core;rank-1")
    add_executable(verify_meshopt_hex_mpi tests/verify_meshopt_hex_mpi.cpp)
    target_link_libraries(verify_meshopt_hex_mpi PRIVATE EONSim::meshopt)
    add_test(NAME meshopt_curved_hex_mpi2 COMMAND "${MPIEXEC_EXECUTABLE}" -n 2
        $<TARGET_FILE:verify_meshopt_hex_mpi> "${CMAKE_CURRENT_BINARY_DIR}/meshopt_hex_mpi_partitions")
    set_tests_properties(meshopt_curved_hex_mpi2 PROPERTIES TIMEOUT 240 PROCESSORS 2 LABELS "core;rank-2")
    add_test(NAME meshopt_hex_transport COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_meshopt_hex_io.py" $<TARGET_FILE:eonsim-meshopt-hex>)
    set_tests_properties(meshopt_hex_transport PROPERTIES TIMEOUT 240 LABELS "core;rank-1")
    add_test(NAME meshopt_hex_transport_mpi2 COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_meshopt_hex_cli_mpi.py" $<TARGET_FILE:eonsim-meshopt-hex> "${MPIEXEC_EXECUTABLE}")
    set_tests_properties(meshopt_hex_transport_mpi2 PROPERTIES TIMEOUT 480 PROCESSORS 2 LABELS "core;rank-1;rank-2")
    add_test(NAME meshopt_cell_metric COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_meshopt_metric.py" $<TARGET_FILE:eonsim-meshopt> "${MPIEXEC_EXECUTABLE}")
    set_tests_properties(meshopt_cell_metric PROPERTIES TIMEOUT 180 PROCESSORS 2 LABELS "core;rank-1;rank-2")
    add_test(NAME meshopt_elliptic_tensor COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_meshopt_elliptic.py" $<TARGET_FILE:eonsim-meshopt> "${MPIEXEC_EXECUTABLE}")
    set_tests_properties(meshopt_elliptic_tensor PROPERTIES TIMEOUT 240 PROCESSORS 2 LABELS "core;rank-1;rank-2")
    add_test(NAME meshopt_planar_slide COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_meshopt_slide.py" $<TARGET_FILE:eonsim-meshopt> "${MPIEXEC_EXECUTABLE}")
    set_tests_properties(meshopt_planar_slide PROPERTIES TIMEOUT 480 PROCESSORS 2 LABELS "core;rank-1;rank-2")
    add_test(NAME meshopt_mixed_cli COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_meshopt_mixed_cli.py" $<TARGET_FILE:eonsim-meshopt-mixed> "${MPIEXEC_EXECUTABLE}")
    set_tests_properties(meshopt_mixed_cli PROPERTIES TIMEOUT 480 PROCESSORS 2 LABELS "core;rank-1;rank-2")
    add_test(NAME meshopt_velocity_kkt COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_meshopt_kkt.py" $<TARGET_FILE:eonsim-meshopt-kkt> "${MPIEXEC_EXECUTABLE}")
    set_tests_properties(meshopt_velocity_kkt PROPERTIES TIMEOUT 180 PROCESSORS 2 LABELS "core;rank-1;rank-2")
    add_executable(verify_meshopt_mixed tests/verify_meshopt_mixed.cpp)
    target_link_libraries(verify_meshopt_mixed PRIVATE EONSim::meshopt)
    foreach(ranks 1 2)
        add_test(NAME meshopt_mixed_elliptic_mpi${ranks} COMMAND "${MPIEXEC_EXECUTABLE}" -n ${ranks}
            $<TARGET_FILE:verify_meshopt_mixed> "${CMAKE_CURRENT_BINARY_DIR}/meshopt_mixed_partition_${ranks}")
        set_tests_properties(meshopt_mixed_elliptic_mpi${ranks} PROPERTIES TIMEOUT 240 PROCESSORS ${ranks} LABELS "core;rank-${ranks}")
    endforeach()
    add_executable(verify_meshopt_ale tests/verify_meshopt_ale.cpp)
    target_link_libraries(verify_meshopt_ale PRIVATE EONSim::meshopt)
    foreach(ranks 1 2)
        add_test(NAME meshopt_nonlinear_ale_mpi${ranks} COMMAND "${MPIEXEC_EXECUTABLE}" -n ${ranks}
            $<TARGET_FILE:verify_meshopt_ale> "${CMAKE_CURRENT_SOURCE_DIR}/cases/poisson/cube.msh"
            "${CMAKE_CURRENT_BINARY_DIR}/meshopt_ale_partition_${ranks}")
        set_tests_properties(meshopt_nonlinear_ale_mpi${ranks} PROPERTIES TIMEOUT 120 PROCESSORS ${ranks} LABELS "core;rank-${ranks}")
    endforeach()
    add_test(NAME meshopt_fsi_nonlinear COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_meshopt_fsi_nonlinear.py" $<TARGET_FILE:eonsim> "${MPIEXEC_EXECUTABLE}")
    set_tests_properties(meshopt_fsi_nonlinear PROPERTIES TIMEOUT 180 PROCESSORS 2 LABELS "core;rank-1;rank-2")
    add_test(NAME meshopt_fsi_tensor COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_meshopt_fsi.py" $<TARGET_FILE:eonsim> "${MPIEXEC_EXECUTABLE}")
    set_tests_properties(meshopt_fsi_tensor PROPERTIES TIMEOUT 180 PROCESSORS 2 LABELS "core;rank-1;rank-2")
    add_test(NAME meshopt_tet4_cli COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_meshopt.py" $<TARGET_FILE:eonsim-meshopt>)
    set_tests_properties(meshopt_tet4_cli PROPERTIES TIMEOUT 180 LABELS "core;rank-1")
    add_test(NAME meshopt_cli_mpi2 COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_meshopt.py" $<TARGET_FILE:eonsim-meshopt> "${MPIEXEC_EXECUTABLE}")
    set_tests_properties(meshopt_cli_mpi2 PROPERTIES TIMEOUT 240 PROCESSORS 2 LABELS "core;rank-1;rank-2")
    include("${CMAKE_CURRENT_LIST_DIR}/EONSimTestLabels.cmake")
