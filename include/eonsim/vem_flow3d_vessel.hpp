#pragma once
#include "eonsim/vem_flow3d_element.hpp"

namespace eonsim::flow3d {

/// Straight, closed NURBS annulus with fixed displacement on both end sections.
/// Only the middle quadratic axial control row is free. Component d of angular
/// control j on layer k has ID 3*(8*k+j)+d. k=0 is the lumen and k=1 the outer
/// wall. Angles start at +x and progress counterclockwise, with odd controls
/// at the tangent intersections of adjacent cardinal points.
struct Vessel {
    int size=0;
    double radius=0,length=0;

    /// Component d of the reference inner-surface trace at (x,y,z),
    /// hypot(x,y)=radius and 0<=z<=length. Dot with the control vector.
    Vector trace(Point x,int d) const;
    Vector mass(const Vector& v) const; ///< Reference-density mass action.
    Vector force(const Vector& u) const; ///< Internal force +dE/du.
    double energy(const Vector& u) const; ///< Stored energy in reference volume.
    Vector tangent(const Vector& u,const Vector& du) const; ///< d(force)[du].
    /// Exact diagonal of M/dt + dt*K_tan(u) for a positive time step.
    Vector diagonal(const Vector& u,double dt) const;

private:
    struct Sample {
        double volume;
        std::array<int,6> ids;
        std::array<double,6> shape;
        std::array<Point,6> gradient;
        std::array<Point,3> displacementGradient(const Vector& u) const;
    };
    std::vector<Sample> samples;
    double thickness=0,density=0,mu=0,lambda=0;
    void validate(const Vector& v) const;
    double elasticity(const Vector& u,const Vector* direction,Vector* result) const;
    friend Vessel vessel(double,double,double,double,double,double);
};

/// Radius, thickness, length, reference density and shear modulus must be
/// positive. The log-J compressible Neo-Hookean law accepts lambda >= 0.
Vessel vessel(double radius,double thickness,double length,double density,double mu,double lambda);
} // namespace eonsim::flow3d
