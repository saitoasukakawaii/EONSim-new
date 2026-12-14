#pragma once
#include "eonsim/meshopt_hex_kernels.hpp"
#include "eonsim/scalar_hex_space.hpp"
#include "eonsim/linear_system.hpp"

namespace eonsim::meshopt {
struct HexOptions {
    HexTarget target; ///< Volume is derived from the mesh and metric; this field supplies metric/Poisson.
    std::vector<Space3::Tensor<double>> cell_metrics;
    double min_relative_jacobian=1e-6;
    int iterations=30,backtracks=24;
    bool matrix_free=false;
    SolverConfig solver{};
};
struct HexResult {
    std::vector<Point> coordinates; ///< Same Q2/Q3 geometry node identities as ScalarHexSpace.
    double energy_before=0,energy_after=0;
    HexQuality before,after;
    int nonlinear_iterations=0,linear_iterations=0,rejected_trials=0;
    std::string status;
};
/// Distributed conforming Q2/Q3 curved geometry optimization on the existing
/// Hex owner/ghost entity space. Coordinates use the same local ordering. Exterior and cross-material nodes are fixed. The input
/// coordinates may already describe a curved map; they are not replaced by Q1.
/// No curved file exporter or production curved fluid/solid solver is implied.
HexResult optimize_hex(MPI_Comm,const MeshPartition&,const ScalarHexSpace&,
                       const std::vector<Point>& coordinates,const HexOptions&);
}
