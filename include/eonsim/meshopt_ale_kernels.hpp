#pragma once
#include "eonsim/solid_element.hpp"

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

/// Freeze the accepted-geometry material tangent at the current Newton state.
SolidElementLinearization ale_hyperelastic_prepare(const Tet4Geometry& accepted,
    const Tet4Vector::State<double>& increment,const AleMaterial&);
Tet4Vector::State<double> ale_hyperelastic_action(const SolidElementLinearization&,
    const Tet4Vector::State<double>& direction);
}
