#include "eonsim/nurbs_orientation.hpp"
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
using namespace eonsim::iga;
using Vector=std::array<double,3>;

void require(bool result,const char* message) {
    if(!result) throw std::runtime_error(message);
}
void rejected(const Patch& patch) {
    try { Orientation test(patch); }
    catch(const std::invalid_argument&) { return; }
    throw std::runtime_error("Accepted invalid NURBS reference map");
}

Patch quarter_tube() {
    Patch tube;
    tube.degree={2,3,1};
    tube.knots[0]={0,0,0,1,1,1};
    tube.knots[1]={0,0,0,0,.18,.6,.6,1,1,1,1};
    tube.knots[2]={-1,-1,2,2};
    for(double r:{1.,1.1}) for(double z:{0.,.1,.2,.4,.6,.8,1.}) {
        tube.control.insert(tube.control.end(),{{r,0,z},{r,r,z},{0,r,z}});
        tube.weights.insert(tube.weights.end(),{1.,std::sqrt(.5),1.});
    }
    return tube;
}

// A cubic x with x'(u) = (u - 1/2)^2 + epsilon. Both endpoints and every
// four-point Gauss abscissa miss the fold for small negative epsilon.
Patch cubic(double epsilon) {
    Patch p;
    p.degree={3,1,1};
    p.knots[0]={0,0,0,0,1,1,1,1};
    p.knots[1]=p.knots[2]={0,0,1,1};
    const auto a=.25+epsilon;
    for(double z:{0.,1.}) for(double y:{0.,1.})
        for(double x:{0.,a/3.,(2*a-.5)/3.,a-1./6.}) {
            p.control.push_back({x,y,z});
            p.weights.push_back(1.);
        }
    return p;
}
} // namespace

int main() {
    auto tube=quarter_tube();
    Orientation orientation(tube);
    std::vector<Vector> move(tube.control.size(),{1e9,-2e9,3e9});
    require(orientation.positive(move),"Rigid translation");
    move.assign(move.size(),{});
    // Collapse only the last nonuniform axial span.
    for(std::size_t j=0;j<move.size();++j) if(tube.control[j][2]==1.) move[j][2]=-.3;
    require(!orientation.positive(move),"Axial reversal on the last span");
    move.assign(move.size(),{});
    move[0][0]=std::numeric_limits<double>::infinity();
    require(!orientation.positive(move),"Nonfinite trial");
    move.clear();
    require(!orientation.positive(move),"Missing controls");
    for(auto& weight:tube.weights) weight=std::scalbn(weight,-1030);
    Orientation rescaled(tube);
    tube.weights[0]=0;
    rejected(tube);

    const auto regular=cubic(.0025),folded=cubic(-.0001);
    Orientation curved(regular);
    rejected(folded);
    for(std::size_t j=0;j<regular.control.size();++j)
        move.push_back({folded.control[j][0]-regular.control[j][0],0,0});
    require(!curved.positive(move),"Narrow interior inversion missed");
    auto edge=regular;
    for(std::size_t j=1;j<edge.control.size();j+=4) edge.control[j][0]=-1e-6;
    rejected(edge);
    std::cout<<"NURBS orientation passed\n";
}
