#pragma once
#include "eonsim/meshopt_kernels.hpp"
#include "eonsim/linear_system.hpp"
#include <string>

namespace eonsim::meshopt {
struct Options {
    enum class Method { laplace, weighted_laplace, metric_graph, linear_elasticity, hyperelastic, winslow, mmpde, tmop_tet4, elliptic_tensor };
    Method method=Method::laplace;
    Space3::Tensor<double> metric{{1,0,0,0,1,0,0,0,1}};
    // Optional local SPD tensors: one per Tet4; for static target models
    // they set shape and the target volume density. No global field copies.
    std::vector<Space3::Tensor<double>> cell_metrics;
    bool matrix_free=false; // Opt-in exact action for M94 target models.
    double weight_power=0.5, poisson=0.25, min_ratio=0, min_relative_volume=1e-6;
    int iterations=20, backtracks=24;
    SolverConfig solver{};
};
struct Quality {
    double minimum=0, mean=0, min_volume=0, volume=0;
};
struct Result {
    std::vector<Point> coordinates;
    Quality before,after;
    int accepted_steps=0,rejected_steps=0,linear_iterations=0,nonlinear_iterations=0;
    double objective_before=0,objective_after=0; ///< Normalized target energy; zero for graph methods.
    std::string status;
};
/// Collective fixed-topology, valid Tet4 static optimization. Coordinates are
/// returned in the partition's owned+ghost order. All tagged exterior
/// nodes and interfaces between independently supplied domains remain unchanged.
/// elliptic_tensor solves a coordinate diffusion PDE on the frozen source geometry.
/// The graph and target-reference models are not the ALE physical-domain PDE.
/// Returns a candidate only after quality and orientation acceptance.
Result optimize(MPI_Comm comm,const MeshPartition& mesh,const Options& options);
/// Distributed physical-domain linear displacement extension. Owned constraints
/// use the existing field layout; return owned+ghost displacement. No history
/// or geometry is committed. Caller must check the moved mesh before acceptance.
/// A scalar coefficient per local element, if supplied, must be positive.
std::vector<double> extend(MPI_Comm comm,const MeshPartition& reference,
    const std::vector<PetscInt>& fixed,const std::vector<double>& values,
    const Options& options,const std::vector<double>& coefficients={});
/// Local Tet4 metrics on a fixed connectivity; positive oriented only. For
/// partitioned meshes use the globally reduced overload below.
Quality quality(const MeshPartition& mesh,const std::vector<Point>& coordinates);
Quality quality(MPI_Comm comm,const MeshPartition& mesh,const std::vector<Point>& coordinates);
}
