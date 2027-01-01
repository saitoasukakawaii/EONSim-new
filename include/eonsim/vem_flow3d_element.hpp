#pragma once

#include <array>
#include <vector>

namespace eonsim::flow3d {
using Point = std::array<double,3>;
using Face = std::vector<int>;
using Vector = std::vector<double>;

/// Lowest-order conforming virtual velocity, constant cell pressure.
/// DoFs are interleaved xyz, first at vertices, then at each face center.
/// All arrays are row major. n = 3*nodes.size(). Coefficients are unitary.
struct Element {
    double volume=0, h=0; ///< Positive volume and cell diameter.
    Point center{}; ///< Volume centroid of the triangulated boundary geometry.
    Point kernel_point{}; ///< Interior point visible from the entire boundary.
    std::vector<Point> nodes;
    std::vector<std::array<int,3>> triangles; ///< Outward oriented surface triangles.
    Vector B; ///< n entries, integral of the divergence.
    Vector mean; ///< 3 x n, exact volume mean of the virtual velocity.
    Vector gradient; ///< 9 x n, mean gradient in row 3*component+direction.
    Vector first_moment; ///< 9 x n, integral of (x_d-center_d)*u_c in row 3*c+d.
    Vector slope; ///< 9 x n, physical gradient of the L2 velocity projection.
    Vector mass, stiffness; ///< n x n, L2 and full-gradient forms.

    /// Accumulate the projected (relative . grad)u against velocity tests.
    void advect(const Vector& relative,const Vector& u,Vector& out) const;

    /// Accumulate the outward boundary integral of (u.v)/2 times the
    /// normal test trace. The caller supplies density and a distinct output.
    void kinetic_flux(const Vector& u,const Vector& v,Vector& out) const;
};

/// Closed star-shaped polyhedron. Face loops use local zero-based indices,
/// either winding and no repeated last point. Each face is the fan to its
/// vertex mean, also for mildly warped faces. Invalid geometry throws.
Element element(const std::vector<Point>& vertices,const std::vector<Face>& faces);

/// Time-averaged outward mesh flux mass matrix on matching face fans.
/// Vertices move linearly over dt. Row-major xyz DoFs, without density.
Vector swept_mass_flux(const Element& old,const Element& now,double dt);

/// Row-major mesh transport for a backward difference with the previous mass.
/// F must be swept_mass_flux(old,now,dt). Annihilates constant velocities
/// and has symmetric sum (M_now - M_old)/dt - F up to roundoff. Reproduces
/// projected advection on affine fields under pure mesh translation.
Vector balanced_mesh_transport(const Element& old,const Element& now,double dt,const Vector& F);
} // namespace eonsim::flow3d
