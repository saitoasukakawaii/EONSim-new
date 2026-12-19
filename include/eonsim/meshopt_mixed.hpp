#pragma once
#include "eonsim/meshopt.hpp"

namespace eonsim::meshopt {
struct MixedOptions {
    Space3::Tensor<double> metric{{1,0,0,0,1,0,0,0,1}};
    // One SPD tensor per locally owned general3d cell, in native order.
    std::vector<Space3::Tensor<double>> cell_metrics;
    double weight_power=.5,min_relative_volume=1e-6,max_layer_change=.2;
    double min_tet_ratio=0,min_prism_quality=0;
    int backtracks=24;
    SolverConfig solver{};
};
struct MixedRegionQuality {
    int physical_tag=0,vertices=0;
    GlobalId cells=0;
    double minimum=0,mean=0,volume=0,minimum_jacobian=0;
};
struct MixedResult {
    std::vector<Point> coordinates; ///< owned + ghost coordinates in physical units.
    std::vector<MixedRegionQuality> before,after;
    double energy_before=0,energy_after=0,max_relative_layer_change=0,step_fraction=0;
    PetscInt linear_iterations=0;
    int rejected_steps=0;
    std::string status;
};
/** Frozen-reference elliptic coordinate optimization of a conforming first-order
 * Tet4/Prism6 general3d partition. Actual mixed basis/physical quadrature, not
 * a split-Tet surrogate. Fixed exterior and material junctions. Require both
 * cell families globally. Every accepted candidate satisfies per-region and
 * per-family shape guards, regional volume, cell volume/Jacobian floors and
 * original prism lift-edge length bounds. No mixed FSI solve or remesh.
 */
MixedResult optimize_mixed(MPI_Comm comm,const MeshPartition& mesh,
                           const MixedOptions& options={});
}
