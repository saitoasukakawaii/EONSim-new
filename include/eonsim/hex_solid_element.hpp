#pragma once
/** @file Reference-configuration Hex8 solid with consistent mass and Q1 interpolation. */
#include "eonsim/solid_element.hpp"

namespace eonsim {
using HexSolidLayout=NodalLayout<Hex8Topology,3>;
using HexSolidElement=SolidElementResult<Hex8Topology>;

/** Gmsh Hex8 ordering, SI coordinates. The constructor certifies the closed
 * reference cell and prepares the unit-density consistent mass. Gradients are
 * evaluated per quadrature point to keep persistent storage bounded. */
class HexSolidGeometry {
public:
    explicit HexSolidGeometry(const std::array<Point,8>& coordinates);
    const std::array<Point,8>& coordinates() const { return coordinates_; }
    double mass(int a,int b) const { return mass_[8*a+b]; }
private:
    std::array<Point,8> coordinates_;
    std::array<double,64> mass_{};
};

/** Same stage convention as the Tet4 solid. The unknown is displacement at
 * dt=0, otherwise velocity. The displacement chain and inertia use separate
 * effective steps. No history mutation, assembly or communication. */
HexSolidElement solid_element(const HexSolidGeometry& geometry,const SolidParameters& parameters,
    const HexSolidLayout::State<double>& state,const HexSolidLayout::State<double>& old_displacement,
    const HexSolidLayout::State<double>& old_velocity,bool compute_tangent=true);
} // namespace eonsim
