#pragma once
#include "eonsim/valve/types.hpp"

namespace eonsim::valve {

/// Three translational DOFs per node. Plane-stress St Venant–Kirchhoff
/// membrane triangles and Kirchhoff bending of reconstructed changes
/// in curvature. No independent directors, shear, mass, loads or constraints.
class Shell {
public:
    /// Reference coordinates, zero-based triangles, Young modulus, Poisson
    /// ratio and reference thickness in a consistent system of units.
    Shell(const Points& reference, const Faces& faces, double E, double nu, double thickness);

    /// Evaluate at absolute current positions. Add dU/dx to a pre-sized
    /// gradient and, if requested, emit additive d²U/dx² entries using
    /// 3*node+component numbering. Return strain energy on this slice.
    /// A collapsed triangle or a fold at the angle branch cut is invalid.
    double assemble(const Points& x, Points& gradient, const Add& add = {},
                    SurfaceSlice slice = {}) const;

private:
    struct Membrane {
        Tri node;
        std::array<std::array<double,2>,3> grad;
        double weight;
    };
    struct Edge {
        std::array<int,4> node;
        double rest, stiffness;
    };
    struct Coupling {
        std::size_t i,j;
        double stiffness;
    };
    std::size_t count_;
    double nu_;
    std::vector<Membrane> membrane_;
    std::vector<Edge> edges_;
    std::vector<Coupling> couplings_;
};

} // namespace eonsim::valve
