#pragma once
#include "eonsim/meshopt_kernels.hpp"

namespace eonsim::meshopt {
/// Q2/Q3 coordinates use the existing tensor ordering, x fastest. The
/// certificate covers the closed reference cube, not just quadrature nodes.
double certify_hex_jacobian(int degree,const std::vector<Point>& coordinates,double floor=0);
struct HexQuality {
    double certified_minimum=0, sample_mean_ratio=0, volume=0;
};
HexQuality hex_quality(int degree,const std::vector<Point>& coordinates,double floor=0);
struct HexTarget {
    double volume=1, poisson=.25;
    Space3::Tensor<double> metric{{1,0,0,0,1,0,0,0,1}};
};
struct HexElement {
    double energy=0;
    std::vector<double> residual,tangent;
};
/// M94 shape-size barrier in metric coordinates, integrated on a fixed
/// target cube. All 27/64 geometry nodes enter the isoparametric Jacobian.
HexElement hex_tmop_element(int degree,const std::vector<Point>& coordinates,
                           const HexTarget& target,bool tangent=true);
/// Exact local directional derivative; no dense element tangent.
std::vector<double> hex_tmop_action(int degree,const std::vector<Point>& coordinates,
    const HexTarget& target,const std::vector<double>& direction);
}
