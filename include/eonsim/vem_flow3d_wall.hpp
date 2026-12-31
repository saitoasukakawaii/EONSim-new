#pragma once
#include "eonsim/vem_flow3d_element.hpp"

namespace eonsim::flow3d {

/// Transverse small-displacement membrane on (x,y,1), 0<=x,y<=1. The
/// physical coordinates themselves parameterize the plane. Only the scalar
/// displacement has a rational quadratic tensor-product basis. Perimeter
/// control values are prescribed zero and excluded from both matrices.
struct Wall {
    int size=0; ///< Number of interior controls, x-index fastest.
    Vector mass,stiffness; ///< Row-major, including areal density and tension.

    /// Interior rational basis at a physical point in the closed unit square.
    Vector basis(double x,double y) const;

private:
    Vector x_knots,y_knots,weights;
    friend Wall membrane(double,double,Vector,Vector,Vector);
};

/// Open quadratic knots with positive spans on [0,1]. Specify all weights
/// including the perimeter, x-index fastest. Empty weights select 1 on the
/// perimeter and 1.125 inside. Defaults give two spans per axis and four
/// active controls. Both physical parameters must be finite and positive.
Wall membrane(double areal_density,double tension,Vector weights={},
              Vector x_knots={0,0,0,.5,1,1,1},Vector y_knots={0,0,0,.5,1,1,1});

} // namespace eonsim::flow3d
