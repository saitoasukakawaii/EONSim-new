cmake_minimum_required(VERSION 3.21)

project(EONSim VERSION 0.1.0 LANGUAGES C CXX)

list(PREPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

if(NOT CMAKE_CONFIGURATION_TYPES AND NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Debug CACHE STRING "Build type" FORCE)
endif()
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
option(BUILD_TESTING "Build numerical and distributed verification" OFF)
option(EONSIM_VERIFY_LOCKED_RUNTIME "Verify the cloud lock's OpenMPI/int32 ABI" OFF)
option(EONSIM_ENABLE_OPENMP "Enable optional threaded FSI element batches when available" ON)
option(EONSIM_ENABLE_ELEMENT_SIMD "Enable SIMD on independent element derivative lanes" ON)
if(EONSIM_ENABLE_OPENMP)
    find_package(OpenMP QUIET COMPONENTS CXX)
endif()
option(MHPC_BUILD_DOCS "Enable the optional Doxygen target" OFF)
if(MHPC_BUILD_DOCS)
    find_package(Doxygen REQUIRED COMPONENTS doxygen)
    add_custom_target(docs
        COMMAND "${CMAKE_COMMAND}" -E make_directory "${CMAKE_CURRENT_SOURCE_DIR}/build/docs"
        COMMAND Doxygen::doxygen "${CMAKE_CURRENT_SOURCE_DIR}/docs/doxygen/Doxyfile"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}" VERBATIM)
endif()

set(EONSIM_ENABLE_PETSC ON CACHE STRING "PETSc runtime: AUTO, ON, or OFF")
include(EONSimBlasLapackProvider)
include(EONSimPETScProvider)
if(NOT EONSIM_HAVE_PETSC)
    message(FATAL_ERROR "EONSim requires PETSc; configure with EONSIM_ENABLE_PETSC=ON and a real-double PETSc installation.")
endif()
find_package(MPI REQUIRED COMPONENTS C CXX)
find_package(yaml-cpp CONFIG REQUIRED)
find_path(EONSIM_METIS_INCLUDE_DIR metis.h HINTS "${EONSIM_PETSC_ROOT}/${EONSIM_PETSC_ARCH}/include" REQUIRED)
find_library(EONSIM_METIS_LIBRARY metis HINTS ${EONSIM_PETSC_LIBRARY_DIRS} "${EONSIM_PETSC_ROOT}/${EONSIM_PETSC_ARCH}/lib" REQUIRED)
find_path(EONSIM_HDF5_INCLUDE_DIR hdf5.h HINTS "${EONSIM_PETSC_ROOT}/${EONSIM_PETSC_ARCH}/include" PATH_SUFFIXES hdf5/serial hdf5/openmpi REQUIRED)
find_library(EONSIM_HDF5_LIBRARY hdf5 HINTS ${EONSIM_PETSC_LIBRARY_DIRS} "${EONSIM_PETSC_ROOT}/${EONSIM_PETSC_ARCH}/lib" PATH_SUFFIXES hdf5/serial hdf5/openmpi REQUIRED)
add_library(EONSimPartitionDeps INTERFACE)
target_include_directories(EONSimPartitionDeps INTERFACE "${EONSIM_METIS_INCLUDE_DIR}" "${EONSIM_HDF5_INCLUDE_DIR}")
target_link_libraries(EONSimPartitionDeps INTERFACE "${EONSIM_METIS_LIBRARY}" "${EONSIM_HDF5_LIBRARY}")

add_library(eonsim_build_options INTERFACE)
target_compile_definitions(eonsim_build_options INTERFACE
    MHPC_DEBUG=$<IF:$<CONFIG:Debug>,1,0>
    EONSIM_BUILD_TYPE="$<CONFIG>"
    EONSIM_ELEMENT_SIMD=$<BOOL:${EONSIM_ENABLE_ELEMENT_SIMD}>
)

add_library(eonsim_core
    src/core/config.cpp
    src/core/boundary_waveforms.cpp
    src/mesh/gmsh.cpp
    src/mesh/mesh_import.cpp
    src/mesh/fsi_domains.cpp
    src/mesh/partition.cpp
    src/fem/scalar_p2_space.cpp
    src/fem/tet4.cpp
    src/fem/boundary_geometry.cpp
    src/fem/field_layout.cpp
    src/algebra/linear_system.cpp
    src/algebra/nonlinear_system.cpp
    src/algebra/solver_diagnostics.cpp
    src/algebra/schur_solver.cpp
    src/algebra/pc_plan.cpp
    src/algebra/rcr_port_pc.cpp
    src/algebra/coupled_velocity_pc.cpp
    src/algebra/pressure_schur_pc.cpp
    src/algebra/interface_patch_pc.cpp
    src/algebra/monolithic_fsi_mg.cpp
    src/algebra/fsi_mg_options.cpp
    src/algebra/distributed_mg_layout.cpp
    src/algebra/deflated_fgmres.cpp
    src/algebra/fsi_level_smoother.cpp
    src/physics/fsi_pressure_operators.cpp
    src/physics/fluid_element.cpp
    src/fem/reduced_layout.cpp
    src/physics/fsi_diagnostics.cpp
    src/physics/fsi.cpp
    src/physics/fsi_output.cpp
    src/physics/fsi_element.cpp
    src/physics/motion.cpp
    src/physics/ale.cpp
    src/physics/solid.cpp
    src/physics/hyperelastic.cpp
    src/physics/solid_element.cpp
    src/physics/fluid.cpp
    src/physics/fluid_boundary.cpp
    src/physics/poisson.cpp
    src/physics/scalar_p2.cpp
    src/physics/scalar2d.cpp
    src/io/checkpoint.cpp
    src/io/vtu.cpp
    src/io/parallel_hdf5.cpp
)
target_include_directories(eonsim_core PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(eonsim_core
    PUBLIC eonsim_build_options PETSc::PETSc MPI::MPI_CXX
    PRIVATE EONSimBLAS::BLASLAPACK yaml-cpp::yaml-cpp EONSimPartitionDeps
)

if(EONSIM_ENABLE_OPENMP AND OpenMP_CXX_FOUND)
    target_link_libraries(eonsim_core PUBLIC OpenMP::OpenMP_CXX)
endif()

add_executable(eonsim src/main.cpp)
target_link_libraries(eonsim PRIVATE eonsim_core)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(eonsim_core PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(eonsim PRIVATE -Wall -Wextra -Wpedantic)
endif()

if(BUILD_TESTING)
    include("${CMAKE_CURRENT_SOURCE_DIR}/cmake/EONSimTests.cmake")
endif()

add_executable(pipe3d_frozen_schur EXCLUDE_FROM_ALL tests/pipe3d_frozen_schur.cpp)
target_link_libraries(pipe3d_frozen_schur PRIVATE eonsim_core)
if(BUILD_TESTING)
    set_property(TARGET pipe3d_frozen_schur PROPERTY EXCLUDE_FROM_ALL FALSE)
    add_test(NAME pipe3d_frozen_schur_mpi2
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_pipe3d_frozen_schur.py"
        $<TARGET_FILE:eonsim> $<TARGET_FILE:pipe3d_frozen_schur> "${MPIEXEC_EXECUTABLE}")
    set_tests_properties(pipe3d_frozen_schur_mpi2 PROPERTIES TIMEOUT 300 PROCESSORS 2
        LABELS "core;rank-1;rank-2" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
endif()
