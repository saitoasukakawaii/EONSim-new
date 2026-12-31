#pragma once
/** Synthetic branch-free arch, not a patient or physiological benchmark.
 * Lengths are in lumen radii. With R=12 mm the arch radius is 36 mm,
 * straight extensions are 24 mm each and the wall is 1.8 mm thick.
 */
#include "eonsim/nurbs_fsi.hpp"
#include <cmath>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace eonsim::iga::aorta {
inline constexpr double bend=3.,leg=2.,thickness=.15,half_core=.4;
inline constexpr std::size_t stride=175;

inline int subdivisions(int level) {
    if(level<0||level>3) throw std::invalid_argument("Expected arch refinement level 0 through 3");
    return 1<<level;
}

struct Site { double x,y,weight; };

// A square core (side=-1) and four sectors. A sector interpolates in
// homogeneous coordinates from a straight edge to a rational quarter circle.
inline Site section(int side,int u,int w,bool solid) {
    if(side<0) return {half_core*(u-1),half_core*(1-w),1.};
    const double c=std::sqrt(.5),radius=solid?1.+w*thickness:1.;
    const double weight=u==1?c:1.;
    const double r=solid?1.:.5*w;
    const double a=1.-r,b=r*weight*radius,d=a+r*weight;
    Site p{(a*half_core+b*(u==1?2.*c:c))/d,
           (u-1)*(a*half_core+b*c)/d,d};
    for(int k=0;k<side;++k) p={-p.y,p.x,p.weight};
    return p;
}

// v follows the flow, first along +z then through two exact quarter arcs
// in the x-z plane and finally along -z. There is no singular polar axis.
inline Patch volume(int side,bool solid=false,int level=0) {
    if(side< -1||side>3||(solid&&side<0)) throw std::invalid_argument("Invalid arch block");
    Patch p;
    p.degree={2,2,solid?1:2};
    p.knots[0]={0,0,0,1,1,1};
    p.knots[1]={0,0,0,1,1,2,2,3,3,4,4,4};
    p.knots[2]=solid?std::vector<double>{0,0,1,1}:p.knots[0];
    for(int w=0;w<=p.degree[2];++w) for(int v=0;v<9;++v) for(int u=0;u<3;++u) {
        const auto q=section(side,u,w,solid);
        const double r=bend+q.x;
        const double x=v<4?r:v==4?0.:-r;
        const double z=v<=2?(v-2)*leg/2:v>=6?(6-v)*leg/2:r;
        p.control.push_back({x,q.y,z});
        p.weights.push_back(q.weight*((v==3||v==5)?std::sqrt(.5):1.));
    }
    // Keep the four original pieces and their double join knots. Bisect
    // each axial span uniformly without changing the rational sweep.
    const int count=subdivisions(level);
    if(count==1) return p;
    std::vector<double> knots;
    for(int i=1;i<4*count;++i)
        if(i%count) knots.push_back(double(i)/count);
    return insert_knots(p,1,knots);
}

// Interpolate 1-r^2 at the nine inlet Greville sites of each fluid block.
// Solve the two quadratic Bernstein collocation systems on the weighted
// data. Sampling the parabola directly at rational controls breaks no slip.
inline std::array<double,9> inlet(int side) {
    constexpr double basis[3][3]={{1.,0.,0.},{.25,.5,.25},{0.,0.,1.}};
    std::array<double,9> value{};
    for(int j=0;j<3;++j) for(int i=0;i<3;++i) {
        double d=0.,x=0.,y=0.;
        for(int w=0;w<3;++w) for(int u=0;u<3;++u) {
            const auto p=section(side,u,w,false);
            const double b=basis[i][u]*basis[j][w]*p.weight;
            x+=b*p.x; y+=b*p.y; d+=b;
        }
        value[3*j+i]=side>=0&&j==2?0.:d-(x*x+y*y)/d;
    }
    for(int i=0;i<3;++i) value[3*i+1]=2.*value[3*i+1]-.5*(value[3*i]+value[3*i+2]);
    for(int i=0;i<3;++i) value[3+i]=2.*value[3+i]-.5*(value[i]+value[6+i]);
    for(int w=0;w<3;++w) for(int u=0;u<3;++u)
        value[3*w+u]/=section(side,u,w,false).weight;
    return value;
}

struct Arch {
    int level;
    std::size_t stations;
    std::vector<FsiPatch> patches;
    std::vector<std::vector<std::size_t>> rows;
    std::vector<const char*> fields;
    std::vector<std::size_t> constraints;
    std::vector<double> profile;

    explicit Arch(int refinement=0):level(refinement),stations(5+4*subdivisions(level)),
                                    fields(stations*stride,nullptr) {
        // Per station: core (36 flow + 27 ALE), sector interiors
        // (32 flow + 24 ALE), lumen wall (32 flow), outer wall (24 solid).
        constexpr int edge[4][3]={{8,5,2},{2,1,0},{0,3,6},{6,7,8}};
        std::vector<std::array<double,4>> site(fields.size());
        std::vector<bool> fixed(fields.size());
        std::vector<double> prescribed(fields.size());
        for(int side=-1;side<4;++side) {
            const auto fluid=volume(side,false,level),wall=side<0?Patch{}:volume(side,true,level);
            const auto crown=stations/2;
            if(fluid.shape()[1]!=stations||fluid.knots[1][crown+1]!=2.||fluid.knots[1][crown+2]!=2.||
               (side>=0&&wall.knots[1]!=fluid.knots[1]))
                throw std::logic_error("Invalid axial stations or missing arch crown");
            if(side<0) patches.emplace_back(fluid);
            else patches.emplace_back(fluid,wall);
            const auto speed=inlet(side);
            auto& map=rows.emplace_back();
            map.reserve(patches.back().size());
            for(int block=0;block<3;++block) {
                const bool mesh=block==1,solid=block==2;
                const auto& part=solid?wall:fluid;
                const int layers=solid?(side<0?0:2):mesh&&side>=0?2:3;
                for(int w=solid?1:0;w<layers;++w) for(std::size_t v=0;v<stations;++v) for(int u=0;u<3;++u) {
                    const bool trace=side>=0&&!solid&&w==2;
                    const int sector=(2*side+u)%8;
                    std::size_t base=v*stride;
                    if(side<0||w==0) {
                        const int core=side<0?3*w+u:edge[side][u];
                        base+=mesh?36+3*core:4*core;
                    } else if(solid) base+=151+3*sector;
                    else if(trace) base+=119+4*sector;
                    else base+=mesh?95+3*sector:63+4*sector;

                    const auto a=3*stations*w+3*v+u;
                    const auto& q=part.control[a];
                    const std::array<double,4> point{q[0],q[1],q[2],part.weights[a]};
                    // The unchanged terminal and crown traces are essential
                    // for identical inlet data and physical probe locations.
                    if(v==0||v==crown||v+1==stations) {
                        const auto s=section(side,u,w,solid);
                        const double r=bend+s.x;
                        if(std::abs(q[0]-(v==0?r:v==crown?0.:-r))>1.e-13||std::abs(q[1]-s.y)>1.e-13||
                           std::abs(q[2]-(v==crown?r:-leg))>1.e-13||std::abs(part.weights[a]-s.weight)>1.e-13)
                            throw std::logic_error("Arch trace changed after refinement");
                    }
                    for(int c=0;c<(block==0?4:3);++c) {
                        const auto row=base+c;
                        const char* name=c==3?"pressure":mesh?"mesh":solid||trace?"solid":"fluid";
                        // Clamp both solid ends and fix the end meshes. Let the
                        // fluid exit under natural traction, including pressure.
                        const bool pin=c!=3&&(v==0||(v+1==stations&&(mesh||solid||trace)));
                        const double bc=v==0&&block==0&&c==2?speed[3*w+u]:0.;
                        if(fields.at(row)&&(std::string_view(fields[row])!=name||site[row]!=point||
                           fixed[row]!=pin||std::abs(prescribed[row]-bc)>1.e-13))
                            throw std::logic_error("Inconsistent arch seam");
                        fields[row]=name; site[row]=point;
                        fixed[row]=pin; prescribed[row]=bc;
                        map.push_back(row);
                    }
                }
            }
            if(map.size()!=patches.back().size()) throw std::logic_error("Invalid arch patch map");
        }
        for(std::size_t row=0;row<fields.size();++row) {
            if(!fields[row]) throw std::logic_error("Missing arch row");
            if(fixed[row]) {
                constraints.push_back(row);
                profile.push_back(prescribed[row]);
            }
        }
    }
};
} // namespace eonsim::iga::aorta
