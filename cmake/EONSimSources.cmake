# Production source ownership. Keep the public eonsim_core link target and executable stable.
add_library(eonsim_config_objects OBJECT
    src/core/config.cpp
    src/core/boundary_waveforms.cpp
)
target_include_directories(eonsim_config_objects PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(eonsim_config_objects PRIVATE eonsim_build_options yaml-cpp::yaml-cpp)
set_target_properties(eonsim_config_objects PROPERTIES POSITION_INDEPENDENT_CODE ON)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(eonsim_config_objects PRIVATE -Wall -Wextra -Wpedantic)
endif()

add_library(eonsim_core $<TARGET_OBJECTS:eonsim_config_objects>)

# mesh
target_sources(eonsim_core PRIVATE
    src/mesh/gmsh.cpp
    src/mesh/mesh_import.cpp
    src/mesh/fsi_domains.cpp
    src/mesh/partition.cpp
)

# fem
target_sources(eonsim_core PRIVATE
    src/fem/scalar_p2_space.cpp
    src/fem/tet4.cpp
    src/fem/boundary_geometry.cpp
    src/fem/field_layout.cpp
)

# algebra
target_sources(eonsim_core PRIVATE
    src/algebra/linear_system.cpp
    src/algebra/nonlinear_system.cpp
    src/algebra/field_acceptance.cpp
    src/algebra/adaptive_pc.cpp
    src/algebra/linear_policy.cpp
    src/algebra/direct_refinement.cpp
    src/algebra/solver_diagnostics.cpp
    src/algebra/schur_solver.cpp
    src/algebra/pc_plan.cpp
    src/algebra/rcr_port_pc.cpp
    src/algebra/coupled_velocity_pc.cpp
    src/algebra/pressure_schur_pc.cpp
    src/algebra/interface_patch_pc.cpp
    src/algebra/monolithic_fsi_mg.cpp
    src/algebra/fsi_mg_transfer.cpp
    src/algebra/fsi_mg_options.cpp
    src/algebra/distributed_mg_layout.cpp
    src/algebra/deflated_fgmres.cpp
    src/algebra/fsi_level_smoother.cpp
)

# physics
target_sources(eonsim_core PRIVATE
    src/physics/fsi_pressure_operators.cpp
    src/physics/fluid_element.cpp
)

# fem
target_sources(eonsim_core PRIVATE
    src/fem/reduced_layout.cpp
)

# physics
target_sources(eonsim_core PRIVATE
    src/physics/fsi_diagnostics.cpp
    src/physics/fsi.cpp
    src/physics/fsi_inlet.cpp
    src/physics/fsi_rcr_port.cpp
    src/physics/fsi_assembly_plan.cpp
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
)

# io
target_sources(eonsim_core PRIVATE
    src/io/checkpoint.cpp
    src/io/vtu.cpp
    src/io/parallel_hdf5.cpp
)
