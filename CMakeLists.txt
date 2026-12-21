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
option(EONSIM_ENABLE_VMS_PACK4 "Use four-column ALE/VMS tangents when targeting AVX2 with GCC or Clang" ON)
option(EONSIM_VMS_CROSSCHECK "Check the AVX2 VMS kernel against all 28 reference derivatives" OFF)
# Keep the target ISA under toolchain control. Switching kernels only rebuilds the FSI element.
if(EONSIM_ENABLE_ELEMENT_SIMD AND EONSIM_ENABLE_VMS_PACK4)
    set_property(SOURCE src/physics/fsi_element.cpp APPEND PROPERTY COMPILE_DEFINITIONS EONSIM_VMS_PACK4=1)
endif()
if(EONSIM_VMS_CROSSCHECK)
    set_property(SOURCE src/physics/fsi_element.cpp APPEND PROPERTY COMPILE_DEFINITIONS EONSIM_VMS_CROSSCHECK=1)
endif()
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
add_library(EONSimMetis INTERFACE)
target_include_directories(EONSimMetis INTERFACE "${EONSIM_METIS_INCLUDE_DIR}")
target_link_libraries(EONSimMetis INTERFACE "${EONSIM_METIS_LIBRARY}")
add_library(EONSimHDF5 INTERFACE)
target_include_directories(EONSimHDF5 INTERFACE "${EONSIM_HDF5_INCLUDE_DIR}")
target_link_libraries(EONSimHDF5 INTERFACE "${EONSIM_HDF5_LIBRARY}" MPI::MPI_CXX)
# Retained for existing consumers; production modules declare each dependency.
add_library(EONSimPartitionDeps INTERFACE)
target_link_libraries(EONSimPartitionDeps INTERFACE EONSimMetis EONSimHDF5)

add_library(eonsim_build_options INTERFACE)
target_compile_definitions(eonsim_build_options INTERFACE
    MHPC_DEBUG=$<IF:$<CONFIG:Debug>,1,0>
    EONSIM_BUILD_TYPE="$<CONFIG>"
    EONSIM_ELEMENT_SIMD=$<BOOL:${EONSIM_ENABLE_ELEMENT_SIMD}>
)

if(EONSIM_ENABLE_OPENMP AND OpenMP_CXX_FOUND)
    target_link_libraries(eonsim_build_options INTERFACE OpenMP::OpenMP_CXX)
endif()
include(EONSimModules)

add_executable(eonsim src/main.cpp)
target_link_libraries(eonsim PRIVATE eonsim_core)
add_executable(eonsim-meshopt apps/meshopt_main.cpp)
target_link_libraries(eonsim-meshopt PRIVATE EONSim::meshopt)
add_executable(eonsim-meshopt-hex apps/meshopt_hex_main.cpp)
target_link_libraries(eonsim-meshopt-hex PRIVATE EONSim::meshopt)
add_executable(eonsim-meshopt-mixed apps/meshopt_mixed_main.cpp)
target_link_libraries(eonsim-meshopt-mixed PRIVATE EONSim::meshopt)
add_executable(eonsim-meshopt-kkt apps/meshopt_kkt_main.cpp)
target_link_libraries(eonsim-meshopt-kkt PRIVATE EONSim::meshopt)
install(TARGETS eonsim-meshopt eonsim-meshopt-hex eonsim-meshopt-mixed eonsim-meshopt-kkt RUNTIME DESTINATION bin)
set(_eonsim_schema "${CMAKE_CURRENT_SOURCE_DIR}/docs/schema/eonsim-case-v1.schema.json")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${_eonsim_schema}")
file(READ "${_eonsim_schema}" EONSIM_CASE_SCHEMA)
configure_file(cmake/eonsim_case_schema.hpp.in generated/eonsim_case_schema.hpp @ONLY)
target_include_directories(eonsim PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/generated")

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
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
