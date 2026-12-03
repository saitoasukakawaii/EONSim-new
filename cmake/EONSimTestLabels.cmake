# Root-directory CTest label and timeout policy; included after all tests are registered.
    # Reuse numerical assertions in the existing tests; labels only select runs.
    set_tests_properties(scalar2d_failure PROPERTIES LABELS "core;mpi-failure;rank-1;rank-2;rank-4")
    set_tests_properties(linear_lifetime linear_lifetime_mpi PROPERTIES LABELS "core;mpi-failure")
    set_tests_properties(solver_failures solver_failures_mpi
        nonlinear_acceptance nonlinear_acceptance_mpi coo_jacobian coo_jacobian_mpi2
        PROPERTIES LABELS "core;mpi-failure")
    set_tests_properties(poisson_verification poisson_parallel fluid_verification
        solid_verification rigid_fsi_verification checkpoint_publication checkpoint_publication_mpi
        restart_block_verification coo_jacobian_mpi4 fluid_coo_verification
        PROPERTIES LABELS "core")
    get_property(eonsim_tests DIRECTORY PROPERTY TESTS)
    foreach(test IN LISTS eonsim_tests)
        get_property(test_timeout TEST ${test} PROPERTY TIMEOUT)
        if(NOT test_timeout)
            set_property(TEST ${test} PROPERTY TIMEOUT 30)
        endif()
        if(test MATCHES "mpi4$" OR test STREQUAL "coo_jacobian_mpi4")
            set_property(TEST ${test} APPEND PROPERTY LABELS "rank-4")
        elseif(test MATCHES "_mpi$|mpi2$")
            set_property(TEST ${test} APPEND PROPERTY LABELS "rank-2")
        elseif(test MATCHES "^(fluid_coo_verification|schur_verification|restart_block_verification)$")
            set_property(TEST ${test} APPEND PROPERTY LABELS "rank-1;rank-2;rank-4")
        elseif(test STREQUAL "poisson_verification")
            set_property(TEST ${test} APPEND PROPERTY LABELS "rank-1")
        elseif(test MATCHES "verification$|^poisson_parallel$|^fluid_element_report$")
            set_property(TEST ${test} APPEND PROPERTY LABELS "rank-1;rank-2")
        else()
            set_property(TEST ${test} APPEND PROPERTY LABELS "rank-1")
        endif()
    endforeach()
