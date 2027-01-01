# Compile each implementation once. Named static modules support narrow consumers;
# the original eonsim_core archive still contains every object for existing replay
# tools which link libeonsim_core.a directly. Private src/ headers are not exported.
include_guard(GLOBAL)

add_library(eonsim_headers INTERFACE)
target_include_directories(eonsim_headers INTERFACE "${PROJECT_SOURCE_DIR}/include")
target_compile_features(eonsim_headers INTERFACE cxx_std_17)
add_library(EONSim::headers ALIAS eonsim_headers)

function(eonsim_module name)
    cmake_parse_arguments(MODULE "" "" "SOURCES;PUBLIC_DEPS;PRIVATE_DEPS" ${ARGN})
    if(MODULE_UNPARSED_ARGUMENTS OR NOT MODULE_SOURCES)
        message(FATAL_ERROR "Invalid source/dependency declaration for ${name}")
    endif()
    add_library(eonsim_${name}_objects OBJECT ${MODULE_SOURCES})
    target_link_libraries(eonsim_${name}_objects PRIVATE
        eonsim_headers eonsim_build_options ${MODULE_PUBLIC_DEPS} ${MODULE_PRIVATE_DEPS})
    if(BUILD_SHARED_LIBS)
        set_target_properties(eonsim_${name}_objects PROPERTIES POSITION_INDEPENDENT_CODE ON)
    endif()
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(eonsim_${name}_objects PRIVATE -Wall -Wextra -Wpedantic)
    endif()
    add_library(eonsim_${name} STATIC EXCLUDE_FROM_ALL $<TARGET_OBJECTS:eonsim_${name}_objects>)
    target_link_libraries(eonsim_${name}
        PUBLIC eonsim_headers eonsim_build_options ${MODULE_PUBLIC_DEPS}
        PRIVATE ${MODULE_PRIVATE_DEPS})
    add_library(EONSim::${name} ALIAS eonsim_${name})
    set_property(GLOBAL APPEND PROPERTY EONSIM_MODULE_OBJECTS $<TARGET_OBJECTS:eonsim_${name}_objects>)
endfunction()

find_package(Threads REQUIRED)
if(EONSIM_ENABLE_CUDA)
    # Keep NVCC independent of the host MPI/PETSc headers and SIMD flags.
    add_library(eonsim_cuda_objects OBJECT src/algebra/linear/gpu_kernels.cu src/algebra/linear/gpu_schur.cu
        src/algebra/linear/gpu_sell.cu)
    add_library(eonsim_cuda_physics_objects OBJECT src/physics/fsi/gpu_volume.cu src/physics/scalar_hex_gpu.cu)
    target_include_directories(eonsim_cuda_physics_objects PRIVATE "${PROJECT_SOURCE_DIR}/include")
    target_compile_options(eonsim_cuda_physics_objects PRIVATE $<$<CUDA_COMPILER_ID:NVIDIA>:--expt-relaxed-constexpr>)
    set_target_properties(eonsim_cuda_objects eonsim_cuda_physics_objects PROPERTIES CUDA_STANDARD 17
        CUDA_STANDARD_REQUIRED ON POSITION_INDEPENDENT_CODE ON)
    set(_eonsim_gpu_deps CUDA::cudart CUDA::cublas CUDA::cusparse)
    set(_eonsim_cuda_runtime CUDA::cudart)
    set(_eonsim_gpu_sources src/algebra/linear/gpu_krylov.cpp src/algebra/linear/gpu_schur.cpp)
    set(_eonsim_gpu_fsi_sources src/physics/fsi/gpu_volume.cpp)
    set_property(SOURCE src/core/gpu_device.cpp src/algebra/linear/gpu_solver.cpp
        src/physics/fsi/assembly.cpp src/physics/fsi/assembly_workspace.cpp src/physics/fsi_element.cpp src/physics/scalar_hex.cpp
        APPEND PROPERTY COMPILE_DEFINITIONS EONSIM_HAVE_CUDA=1)
endif()
eonsim_module(runtime SOURCES
    src/core/petsc_runtime.cpp
    src/core/gpu_device.cpp
    src/core/solve_progress.cpp
    PUBLIC_DEPS PETSc::PETSc MPI::MPI_CXX Threads::Threads
    PRIVATE_DEPS ${_eonsim_cuda_runtime})

# Local geometry and kernels do not acquire PETSc, MPI, YAML, HDF5 or METIS.
eonsim_module(geometry SOURCES
    src/fem/vem.cpp
    src/fem/scalar_element.cpp
    src/fem/scalar_p2_space.cpp
    src/fem/scalar3d_element.cpp
    src/fem/scalar_hex_space.cpp
    src/fem/tet4.cpp
    src/fem/boundary_geometry.cpp)

eonsim_module(config SOURCES
    src/core/vem_config.cpp
    src/core/config.cpp
    src/core/boundary_waveforms.cpp
    PRIVATE_DEPS yaml-cpp::yaml-cpp)

eonsim_module(mesh SOURCES
    src/mesh/vem_mesh.cpp
    src/mesh/gmsh.cpp
    src/mesh/gmsh3d.cpp
    src/mesh/mesh_import.cpp
    src/mesh/fsi_domains.cpp
    src/mesh/reference_projection.cpp
    src/mesh/partition.cpp
    src/mesh/scalar_hex_space_io.cpp
    PUBLIC_DEPS eonsim_geometry
    PRIVATE_DEPS EONSimMetis EONSimHDF5)

eonsim_module(fem SOURCES
    src/fem/field_layout.cpp
    src/fem/form_graph.cpp
    src/fem/problem_plan.cpp
    src/fem/scalar_hex_layout.cpp
    src/fem/taylor_hood_space.cpp
    src/fem/trace_layout.cpp
    src/fem/trace_search.cpp
    src/fem/scalar_space.cpp
    src/fem/reduced_layout.cpp
    PUBLIC_DEPS eonsim_runtime eonsim_mesh)

eonsim_module(algebra SOURCES
    src/algebra/linear_system.cpp
    src/algebra/linear/gpu_solver.cpp
    ${_eonsim_gpu_sources}
    src/algebra/linear/block_operator.cpp
    src/algebra/nonlinear_system.cpp
    src/algebra/nonlinear/field_acceptance.cpp
    src/algebra/nonlinear/snes_callbacks.cpp
    src/algebra/nonlinear/matrix_free_operator.cpp
    src/algebra/nonlinear/nonlinear_workspace.cpp
    src/algebra/linear/krylov_convergence.cpp
    src/algebra/linear/iterative_refinement.cpp
    src/algebra/linear/linear_policy.cpp
    src/algebra/linear/outer_fgmres.cpp
    src/algebra/linear/linear_callbacks.cpp
    src/algebra/preconditioner/adaptive_pc.cpp
    src/algebra/solver_diagnostics.cpp
    src/algebra/schur_solver.cpp
    src/algebra/pc_plan.cpp
    src/algebra/preconditioner/pc_options.cpp
    src/algebra/preconditioner/pc_coarse.cpp
    src/algebra/preconditioner/pc_workspace.cpp
    src/algebra/preconditioner/pc_factory.cpp
    src/algebra/rcr_port_pc.cpp
    src/algebra/coupled_velocity_pc.cpp
    src/algebra/pressure_schur_pc.cpp
    src/algebra/interface_patch_pc.cpp
    src/algebra/monolithic_fsi_mg.cpp
    src/algebra/fsi_mg_options.cpp
    src/algebra/multigrid/coarse_space.cpp
    src/algebra/multigrid/transfer.cpp
    src/algebra/multigrid/hierarchy.cpp
    src/algebra/multigrid/coarse_solver.cpp
    src/algebra/multigrid/solid_return.cpp
    src/algebra/multigrid/cycle.cpp
    src/algebra/multigrid/diagnostics.cpp
    src/algebra/distributed_mg_layout.cpp
    src/algebra/deflated_fgmres.cpp
    src/algebra/fsi_level_smoother.cpp
    PUBLIC_DEPS eonsim_runtime eonsim_fem
    PRIVATE_DEPS EONSimBLAS::BLASLAPACK ${_eonsim_gpu_deps})
if(EONSIM_ENABLE_CUDA)
    target_sources(eonsim_algebra PRIVATE $<TARGET_OBJECTS:eonsim_cuda_objects>)
    set_property(GLOBAL APPEND PROPERTY EONSIM_MODULE_OBJECTS $<TARGET_OBJECTS:eonsim_cuda_objects>)
endif()

eonsim_module(kernels SOURCES
    src/physics/heat_mass3d_element.cpp
    src/physics/scalar_operators.cpp
    src/physics/stokes2d_element.cpp
    src/physics/scalar_hex_element.cpp
    src/physics/fluid_element.cpp
    src/physics/hex_fluid_element.cpp
    src/physics/fsi_element.cpp
    src/physics/fsi/mapped_element.cpp
    src/physics/hyperelastic.cpp
    src/physics/solid_element.cpp
    src/physics/hex_solid_element.cpp
    src/physics/vem3d_element.cpp
    src/physics/vem3d_contact.cpp
    src/meshopt/ale_kernels.cpp
    PUBLIC_DEPS eonsim_geometry)

eonsim_module(io SOURCES
    src/io/vem_vtu.cpp
    src/io/checkpoint.cpp
    src/io/vtu.cpp
    src/io/sampled_output.cpp
    src/io/parallel_hdf5.cpp
    PUBLIC_DEPS MPI::MPI_CXX
    PRIVATE_DEPS EONSimHDF5)

eonsim_module(topopt_filter SOURCES
    src/topopt/density.cpp
    src/topopt/halo.cpp
    PUBLIC_DEPS MPI::MPI_CXX)

eonsim_module(physics SOURCES
    ${_eonsim_gpu_fsi_sources}
    src/topopt/optimizer.cpp
    src/physics/fsi_pressure_operators.cpp
    src/physics/fsi_diagnostics.cpp
    src/physics/fsi.cpp
    src/physics/fsi_output.cpp
    src/physics/fsi/assembly_plan.cpp
    src/physics/fsi/assembly_workspace.cpp
    src/physics/fsi/rcr_coupling.cpp
    src/physics/fsi/boundary.cpp
    src/physics/fsi/state.cpp
    src/physics/fsi/assembly.cpp
    src/physics/fsi/mapped_assembly.cpp
    src/physics/fsi/stage_sensitivity.cpp
    src/physics/fsi/history_sensitivity.cpp
    src/physics/motion.cpp
    src/physics/ale.cpp
    src/physics/solid.cpp
    src/physics/thermoelastic.cpp
    src/physics/fluid.cpp
    src/physics/fluid_boundary.cpp
    src/physics/poisson.cpp
    src/physics/scalar_assembly.cpp
    src/physics/scalar_material_plan.cpp
    src/physics/scalar_p2.cpp
    src/physics/scalar2d.cpp
    src/physics/stokes2d.cpp
    src/physics/heat_mass3d.cpp
    src/physics/scalar3d.cpp
    src/physics/scalar_hex.cpp
    src/physics/reference_interface.cpp
    PUBLIC_DEPS eonsim_algebra eonsim_kernels eonsim_config eonsim_io eonsim_topopt_filter
    PRIVATE_DEPS ${_eonsim_cuda_runtime})
if(EONSIM_ENABLE_CUDA)
    target_sources(eonsim_physics PRIVATE $<TARGET_OBJECTS:eonsim_cuda_physics_objects>)
    set_property(GLOBAL APPEND PROPERTY EONSIM_MODULE_OBJECTS $<TARGET_OBJECTS:eonsim_cuda_physics_objects>)
endif()

# Keep the polygon driver independent of the fixed-topology FSI drivers.
eonsim_module(vem SOURCES
    src/physics/vem_problem.cpp
    PUBLIC_DEPS eonsim_algebra eonsim_config eonsim_io)

# Independent mesh optimization consumes existing FEM/algebra and local kernels.
eonsim_module(meshopt_kernels SOURCES
    src/meshopt/kernels.cpp
    src/meshopt/hex_kernels.cpp
    PUBLIC_DEPS eonsim_geometry eonsim_kernels)

eonsim_module(meshopt SOURCES
    src/meshopt/optimizer.cpp
    src/meshopt/hex_optimizer.cpp
    src/meshopt/hex_transport.cpp
    src/meshopt/metric_deck.cpp
    src/meshopt/planar_slide.cpp
    src/meshopt/mixed_optimizer.cpp
    src/meshopt/velocity_kkt.cpp
    src/meshopt/ale_optimizer.cpp
    PUBLIC_DEPS eonsim_algebra eonsim_kernels eonsim_meshopt_kernels)

# Polyhedral flow and rational membrane. The reference MPI path can run
# independently of PETSc. The KSP adapter reuses the project's algebra layer.
eonsim_module(flow3d_kernels SOURCES
    src/fem/vem_flow3d_element.cpp
    src/fem/vem_flow3d_quadratic.cpp
    src/fem/vem_flow3d_transport2.cpp
    src/fem/vem_flow3d_ale2.cpp
    src/fem/vem_flow3d_reconstruction.cpp
    src/physics/vem_flow3d_vessel.cpp
    src/physics/vem_flow3d_wall.cpp)
eonsim_module(flow3d SOURCES
    src/algebra/vem_flow3d_mpi.cpp
    src/physics/vem_flow3d.cpp
    src/physics/vem_flow3d_stokes2.cpp
    src/physics/vem_flow3d_transient2.cpp
    PUBLIC_DEPS eonsim_flow3d_kernels MPI::MPI_CXX)
eonsim_module(flow3d_petsc SOURCES
    src/algebra/vem_flow3d_petsc.cpp
    PUBLIC_DEPS eonsim_flow3d eonsim_algebra)

# Separate solid driver. Share constitutive laws, distributed algebra and VTK
# helpers without linking the FEM solid driver or assuming a fixed topology.
eonsim_module(vem3d SOURCES
    src/core/vem3d_case.cpp
    src/mesh/vem3d_partition.cpp
    src/physics/vem3d.cpp
    src/physics/vem3d_interface.cpp
    src/io/vem3d_output.cpp
    PUBLIC_DEPS eonsim_algebra eonsim_kernels
    PRIVATE_DEPS eonsim_io yaml-cpp::yaml-cpp)

get_property(_eonsim_objects GLOBAL PROPERTY EONSIM_MODULE_OBJECTS)
add_library(eonsim_core ${_eonsim_objects})
target_link_libraries(eonsim_core
    PUBLIC eonsim_headers eonsim_build_options PETSc::PETSc MPI::MPI_CXX Threads::Threads
    PRIVATE EONSimBLAS::BLASLAPACK yaml-cpp::yaml-cpp EONSimMetis EONSimHDF5 ${_eonsim_gpu_deps})
add_library(EONSim::core ALIAS eonsim_core)

include("${CMAKE_CURRENT_LIST_DIR}/EONSimValve.cmake")
