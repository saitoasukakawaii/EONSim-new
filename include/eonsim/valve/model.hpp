#pragma once
#include "eonsim/valve/types.hpp"
#include <optional>

namespace eonsim::valve {

// Dimensionless, with scales R, U, rho_f; stresses in rho_f U^2, time in R/U.
// The five cases switch on physical fields. No prescribed leaflet trajectory.
enum class Case { single, double_valve, triple, elastic, root };
struct Parameters {
    Case model=Case::root;
    int sectors=12, quadrature=0; // Zero integrates each Tri3–Tet4 intersection.
    double thickness=.04, young=110., wall_young=700., viscosity=.002;
    double normal=300., tangential=1., contact_k=32.;
    // Smooth reversal starts with a closing pressure.
    double pressure=.12, period=6., dt=.125, closing_bias=.05;
    bool bdf2=true, multiplier=true;
    double metric_dt=.125;
    // Discontinuous linear traction adds two zero-mean modes per face.
    bool linear_multiplier=false;
    std::optional<double> moment_compliance; // default 1/normal, zero is a hard constraint
    int gap_resolution=0; // 0 disables measurement, 1..32 subintervals on each ruled patch
    double setback=.9; // half the reference commissural distance in tip gap units
};
struct Attachment {
    int left=-1,right=-1;
    double fraction=0; // material interpolation on an annular edge
};
struct Anatomy {
    Points grid, leaf;
    Tets fluid,wall;
    Faces faces;
    std::vector<int> label, tips;
    std::vector<Attachment> seam;
    // nf counts local fluid nodes, including ghosts. The original ring
    // strides no longer address nodes after a volume partition is compacted.
    int nf=0,stride=0,outer=0;
    struct NodeTag { bool end,boundary,inlet; };
    std::vector<NodeTag> tags; // Only needed on compacted meshes.
    bool end(int i) const;
    bool boundary(int i) const;
    bool inlet(int i) const;
};
/// Generate conforming Tet4 fluid and wall layers, and independent shell patches.
Anatomy anatomy(const Parameters& p);
} // namespace eonsim::valve
