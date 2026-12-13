#pragma once
#include "eonsim/meshopt.hpp"

namespace eonsim::meshopt {
/// Pure artificial-mesh material on the accepted configuration. No inertia,
/// physical traction, previous state mutation or independent fluid solve.
struct AleMaterial {
    double young=1,poisson=.25,min_relative_volume=1e-6;
};
SolidElement ale_hyperelastic_element(const Tet4Geometry& accepted,
    const Tet4Vector::State<double>& increment,const AleMaterial&,bool tangent=true);
Tet4Vector::State<double> ale_hyperelastic_action(const Tet4Geometry& accepted,
    const Tet4Vector::State<double>& increment,const Tet4Vector::State<double>& direction,
    const AleMaterial&);

struct NonlinearAleOptions {
    double poisson=.25,weight_power=0,min_relative_volume=1e-6,min_mean_ratio=0;
    double initial_fraction=1,minimum_fraction=1./1024;
    int maximum_attempts=64;
    bool matrix_free=false;
    SolverConfig solver{};
};
struct NonlinearAleResult {
    std::vector<double> increment; // owned + ghost, relative to input accepted mesh
    Quality before,after;
    double energy=0;
    int accepted_stages=0,rejected_stages=0,nonlinear_iterations=0,linear_iterations=0;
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
