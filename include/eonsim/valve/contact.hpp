#pragma once

#include "eonsim/valve/types.hpp"

namespace eonsim::valve {

struct ContactResult {
    double energy = 0;
    double penetration = 0;  // largest positive thickness - midsurface distance
    int interfaces = 0;      // distinct contacting leaflet pairs
    int active = 0;          // unordered active triangle pairs
};

// Discrete frictionless penalty. Each nonincident triangle pair of different
// leaflets contributes k/2 * max(thickness - distance, 0)^2. For identical
// leaflets thickness is the full physical thickness. k has units force/length
// per triangle pair and must be scaled with resolution. Use distinct node IDs
// for independent surfaces. Faces sharing a node are treated as sewn together.
//
// Accumulate dE/dx into a separate pre-sized gradient and d²E/dx² into add.
// The tangent differentiates the closest-point coordinates on a smooth branch.
// At tied closest features (parallel contact) use the mean of limiting branches.
// Reevaluate at every trial. Intersecting or collapsed midsurfaces throw
// std::domain_error. Discard partial contributions after any failure.
ContactResult contact(const Points& x, const Faces& faces, const std::vector<int>& face_leaflet_id,
                      double thickness, double stiffness, Points& gradient, const Add& add = {});

// Conservative step bound for linear trial paths x + alpha * dx. Limits relative
// displacement of each nonincident pair to safety * current distance. This
// guards against crossing through an opposing midsurface between trial states.
// It does not prevent a shell element from collapsing or bound self-contact.
double contact_step_limit(const Points& x, const Points& dx, const Faces& faces,
                          const std::vector<int>& face_leaflet_id, double safety = 0.8);

} // namespace eonsim::valve
