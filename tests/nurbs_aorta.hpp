#pragma once
/** Synthetic branch-free arch, not a patient or physiological benchmark.
 * Lengths are in lumen radii. With R=12 mm the arch radius is 36 mm,
 * straight extensions are 24 mm each and the wall is 1.8 mm thick.
 */
#include "eonsim/nurbs_fsi.hpp"
#include <algorithm>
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

inline int cross_subdivisions(int level) {
    if(level<0||level>2) throw std::invalid_argument("Expected cross-section level 0 through 2");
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

inline std::array<double,9> inlet(int side);

// v follows the flow, first along +z then through two exact quarter arcs
// in the x-z plane and finally along -z. There is no singular polar axis.
inline Patch volume(int side,bool solid=false,int level=0,int cross_level=0,
                    std::vector<double>* speed=nullptr) {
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
    std::vector<double> knots;
    for(int i=1;i<4*count;++i)
        if(i%count) knots.push_back(double(i)/count);
    if(!knots.empty()) p=insert_knots(p,1,knots);

    // Extend the prescribed inlet trace by zero off v-min. Refining the
    // same rational field as the geometry preserves the original inflow.
    if(speed) {
        if(solid) throw std::invalid_argument("Solid arch block has no inlet data");
        const auto data=inlet(side);
        const auto nv=p.shape()[1];
        speed->assign(p.control.size(),0.);
        for(int w=0;w<3;++w) for(int u=0;u<3;++u)
            (*speed)[3*nv*w+u]=data[3*w+u];
    }
    const int cross=cross_subdivisions(cross_level);
    knots.clear();
    for(int i=1;i<cross;++i) knots.push_back(double(i)/cross);
    if(!knots.empty()) for(int d:{0,2}) p=insert_knots(p,d,knots,speed);
    return p;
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
    int level,cross_level;
    std::size_t stations,width,ring,inner,station_rows;
    std::vector<FsiPatch> patches;
    std::vector<std::vector<std::size_t>> rows;
    std::vector<const char*> fields;
    std::vector<std::size_t> constraints;
    std::vector<double> profile;
    using Probe=std::vector<std::pair<std::size_t,double>>;
    Probe center_pressure,crown_displacement;

    explicit Arch(int refinement=0,int cross=0)
        :level(refinement),cross_level(cross),stations(5+4*subdivisions(level)),
         width(2+cross_subdivisions(cross)),ring(4*(width-1)),inner(width*width+ring*(width-2)),
         station_rows(7*inner+4*ring+3*ring*(width-2)),fields(stations*station_rows,nullptr) {
        // The core has width² controls. Each concentric ring contributes
        // width-1 controls per sector and identifies the two seam endpoints.
        // The solid radial direction is linear, with width-1 layers in all.
        const auto core=width*width;
        const auto edge=[&](int side,std::size_t u) {
            if(side==0) return core-1-u*width;
            if(side==1) return width-1-u;
            if(side==2) return u*width;
            return core-width+u;
        };
        std::vector<std::array<double,4>> site(fields.size());
        std::vector<bool> fixed(fields.size());
        std::vector<double> prescribed(fields.size());
        for(int side=-1;side<4;++side) {
            std::vector<double> speed;
            const auto fluid=volume(side,false,level,cross,&speed);
            const auto wall=side<0?Patch{}:volume(side,true,level,cross);
            const auto crown=stations/2;
            if(fluid.shape()[1]!=stations||fluid.knots[1][crown+1]!=2.||fluid.knots[1][crown+2]!=2.||
               (side>=0&&wall.knots[1]!=fluid.knots[1]))
                throw std::logic_error("Invalid axial stations or missing arch crown");
            if(side<0) patches.emplace_back(fluid);
            else patches.emplace_back(fluid,wall);

            auto& map=rows.emplace_back();
            map.reserve(patches.back().size());
            for(int block=0;block<3;++block) {
                const bool mesh=block==1,solid=block==2;
                const auto& part=solid?wall:fluid;
                const auto layers=solid?(side<0?0:width-1):mesh&&side>=0?width-1:width;
                for(std::size_t w=solid?1:0;w<layers;++w) for(std::size_t v=0;v<stations;++v)
                    for(std::size_t u=0;u<width;++u) {
                    const bool trace=side>=0&&!solid&&w+1==width;
                    std::size_t base=v*station_rows;
                    if(side<0||w==0) {
                        const auto i=side<0?width*w+u:edge(side,u);
                        base+=mesh?4*core+3*i:4*i;
                    } else {
                        const auto sector=((width-1)*side+u)%ring;
                        const auto i=(w-1)*ring+sector;
                        if(solid) base+=7*inner+4*ring+3*i;
                        else if(trace) base+=7*inner+4*sector;
                        else base+=7*core+(mesh?4*(inner-core)+3*i:4*i);
                    }

                    const auto a=width*(stations*w+v)+u;
                    const auto& q=part.control[a];
                    const std::array<double,4> point{q[0],q[1],q[2],part.weights[a]};
                    // The unchanged terminal and crown traces are essential
                    // for identical inlet data and physical probe locations.
                    if(cross==0 && (v==0||v==crown||v+1==stations)) {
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
                        const double bc=v==0&&block==0&&c==2?speed[a]:0.;
                        // Reversed sector edges interpolate the same controls in
                        // the opposite order, which can cost a few ulps after insertion.
                        const auto same=[cross](double x,double y) {
                            return cross==0?x==y:std::abs(x-y)<1.e-14;
                        };
                        if(fields.at(row)&&(std::string_view(fields[row])!=name||
                           !std::equal(point.begin(),point.end(),site[row].begin(),same)||
                           fixed[row]!=pin||std::abs(prescribed[row]-bc)>1.e-13))
                            throw std::logic_error("Inconsistent arch seam");
                        fields[row]=name; site[row]=point;
                        fixed[row]=pin; prescribed[row]=bc;
                        map.push_back(row);
                    }
                }
            }
            if(map.size()!=patches.back().size()) throw std::logic_error("Invalid arch patch map");
            // At 1/2 the coarse quadratic Bernstein weights are 1:2:1.
            // After bisection this is a simple interior knot, so symmetry
            // leaves two equal nonzero basis values. Include rational weights.
            const auto mid=[&](std::size_t i){
                if(width==3) return i==1?.5:.25;
                return i==width/2-1||i==width/2?.5:0.;
            };
            if(side<=0) {
                auto& probe=side<0?center_pressure:crown_displacement;
                double sum=0.;
                std::array<double,3> position{};
                for(std::size_t w=side<0?0:width-1;w<width;++w) for(std::size_t u=0;u<width;++u) {
                    const auto a=width*(stations*w+(side<0?0:crown))+u;
                    const auto b=mid(u)*(side<0?mid(w):1.)*fluid.weights[a];
                    if(!b) continue;
                    probe.emplace_back(map.at(4*a+(side<0?3:2)),b);
                    for(int i=0;i<3;++i) position[i]+=b*fluid.control[a][i];
                    sum+=b;
                }
                if(!(sum>0.) || std::abs(position[0]/sum-(side<0?bend:0.))>1.e-13 ||
                   std::abs(position[1]/sum)>1.e-13 || std::abs(position[2]/sum-(side<0?-leg:bend+1.))>1.e-13)
                    throw std::logic_error("Arch probe moved after refinement");
                for(auto& entry:probe) entry.second/=sum;
            }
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
