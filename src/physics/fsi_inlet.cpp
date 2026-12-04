#include "fsi_inlet.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace eonsim::fsi_detail {
// The circular profile is radial within its own plane. Evaluate it once per
// node before normalizing the complete discrete face flux over all ranks.
double inlet_profile(const FsiFlowRate& flow,const Point& x,const Point& inward) {
    if(flow.circular) {
        Point offset{};
        double distance=0,scale=std::max(1.0,flow.radius);
        for(int j=0;j<3;++j) {
            offset[j]=x[j]-flow.center[j];
            distance+=offset[j]*inward[j];
            scale=std::max({scale,std::abs(x[j]),std::abs(flow.center[j])});
        }
        const double tolerance=std::max(1e-12,32*std::numeric_limits<double>::epsilon()*scale);
        if(std::abs(distance)>tolerance) throw std::runtime_error("FSI flow inlet outside circle plane");
        double radial_square=0;
        for(int j=0;j<3;++j) {
            const double radial=(offset[j]-distance*inward[j])/flow.radius;
            radial_square+=radial*radial;
        }
        if(!std::isfinite(radial_square)||radial_square>1+1e-12) throw std::runtime_error("FSI flow inlet outside circle");
        return std::max(0.,1-radial_square);
    }
    double shape=1;
    for(int j=0;j<3;++j) {
        if(x[j]<flow.lower[j]-1e-12||x[j]>flow.upper[j]+1e-12) throw std::runtime_error("FSI flow inlet outside rectangle");
        if(j!=flow.axis) {
            const double r=std::clamp((x[j]-flow.lower[j])/(flow.upper[j]-flow.lower[j]),0.,1.);
            shape*=r*(1-r);
        }
    }
    return shape;
}

} // namespace eonsim::fsi_detail
