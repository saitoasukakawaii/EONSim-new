#pragma once
#include "eonsim/meshopt.hpp"
#include "eonsim/meshopt_ale_kernels.hpp"

namespace eonsim::meshopt {
struct NonlinearAleOptions {
    double poisson=.25,weight_power=0,min_relative_volume=1e-6,min_mean_ratio=0;
    double initial_fraction=1,minimum_fraction=1./1024;
    int maximum_attempts=64;
    bool matrix_free=false;
    bool diffusion_pc=false; ///< Frozen positive vector Laplacian P; requires exact matrix-free J.
    bool linear_path_guard=false; ///< Certify source-to-trial straight-line Tet4 geometry.
    SolverConfig solver{};
};
struct NonlinearAleResult {
    std::vector<double> increment; // owned + ghost, relative to input accepted mesh
    Quality before,after;
    double energy=0;
    int accepted_stages=0,rejected_stages=0,nonlinear_iterations=0,linear_iterations=0;
    PetscInt matrix_free_actions=0,pc_assemblies=0;
};
/// Collective, fully prescribed exterior Tet4 displacement extension using
/// the fixed accepted configuration and nHK/M94 artificial material.
/// Constraints are owned, sorted and unique; all exterior components must
/// be prescribed. Optional additional interior constraints are permitted.
/// Load continuation scales only the prescribed increment, not physical time.
/// No partial success is returned: either reach fraction 1 with the quality
/// floors satisfied or throw StepRejected. The accepted mesh is never mutated.
/// NonlinearSystem and the existing linear extension are reused; no new solver.
NonlinearAleResult extend_hyperelastic(MPI_Comm,const MeshPartition& accepted,
    const std::vector<PetscInt>& fixed,const std::vector<double>& increments,
    const NonlinearAleOptions& options={});
}
