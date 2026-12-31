#pragma once
/** Synthetic three-branch extension of the arch fixture. The outer sector
 * is a stationary roof with three open mouths. The other three sectors
 * have deformable solid walls clamped at the roof edges and the two ends.
 */
#include "nurbs_aorta.hpp"
#include "eonsim/nurbs_port.hpp"
#include <algorithm>
#include <map>

namespace eonsim::iga::aorta {

struct Branched {
    using Index=std::size_t;
    using Weights=std::vector<std::pair<Index,double>>;
    static constexpr Index stations=19,width=181;
    static constexpr std::array<Index,3> mouth{4,8,12};
    static constexpr std::array<double,3> taper{.55,.42,.46};
    std::vector<FsiPatch> patches;
    std::vector<std::vector<Index>> rows;
    std::vector<const char*> fields;
    std::vector<Index> constraints;
    std::vector<double> profile;
    std::array<Weights,4> outlets; // Main descending end followed by the three side branches.
    Weights inlet;                 // Signed outward, like all four outlets.
    std::array<Index,3> wall_probe{}; // Free inner-bend velocity control at the crown.

    // Make every mouth a whole quadratic Bezier face. Double knots keep
    // the free center basis supported only within its own opening.
    static Patch trunk(int side,bool solid=false) {
        return insert_knots(volume(side,solid),1,
            {1.55,1.55,1.70,1.70,1.85,1.85,2.15,2.15,2.30,2.30});
    }

    // Copy the full homogeneous mouth trace, then project onto a smaller
    // perpendicular terminal section. Equal weights along each w line
    // make the sweep linear in w, with a quadratic axial velocity space.
    static Patch branch(const Patch& roof,Index k) {
        Patch p;
        p.degree={2,2,2};
        for(auto& t:p.knots) t={0.,0.,0.,1.,1.,1.};
        const Index start=mouth.at(k);
        const auto& v=roof.knots[1];
        if(roof.shape()!=std::array<Index,3>{3,stations,3} ||
           v[start+1]!=v[start+2]||v[start+2]>=v[start+3]||v[start+3]!=v[start+4])
            throw std::logic_error("Invalid branch root knot interval");
        const Index root=6*stations+3*start;
        const auto& mid=roof.control.at(root+4);
        const double r=std::hypot(mid[0],mid[2]),nx=mid[0]/r,nz=mid[2]/r;
        for(int w=0;w<3;++w) for(Index j=0;j<9;++j) {
            const auto& q=roof.control.at(root+j);
            const double t=taper[k]*(-nz*q[0]+nx*q[2]),a=.5*w;
            constexpr double end=bend+1.+1.5;
            p.control.push_back({(1.-a)*q[0]+a*(end*nx-t*nz),
                                 (1.-a)*q[1]+a*taper[k]*q[1],
                                 (1.-a)*q[2]+a*(end*nz+t*nx)});
            p.weights.push_back(roof.weights.at(root+j));
        }
        return p;
    }

    Branched():fields(stations*width+3*18*7,nullptr) {
        // Cross-section rows 0..150 match the unrefined Arch. The roof
        // owns three extra ALE triples. Seven outer wall triples remain.
        constexpr int edge[4][3]={{8,5,2},{2,1,0},{0,3,6},{6,7,8}};
        std::vector<std::array<double,4>> site(fields.size());
        std::vector<bool> fixed(fields.size());
        std::vector<double> value(fields.size());
        auto add=[&](Index row,const Patch& p,Index a,const char* field,bool pin,double bc=0.) {
            const auto& q=p.control.at(a);
            const std::array<double,4> point{q[0],q[1],q[2],p.weights.at(a)};
            if(fields.at(row)&&(std::string_view(fields[row])!=field||site[row]!=point||
                               fixed[row]!=pin||std::abs(value[row]-bc)>1.e-13))
                throw std::logic_error("Inconsistent branched arch seam");
            fields[row]=field;
            site[row]=point;
            fixed[row]=pin;
            value[row]=bc;
            rows.back().push_back(row);
        };
        auto port=[&](Weights& dst,const Patch& p,int axis,bool upper) {
            for(const auto& [slot,w]:fixed_flux_weights(p,axis,upper))
                dst.emplace_back(rows.back().at(slot),w);
        };

        const auto roof=trunk(0);
        for(int side=-1;side<4;++side) {
            const auto fluid=side==0?roof:trunk(side),wall=side>0?trunk(side,true):Patch{};
            if(side>0) patches.emplace_back(fluid,wall);
            else patches.emplace_back(fluid);
            rows.emplace_back().reserve(patches.back().size());
            const auto speed=aorta::inlet(side);
            for(int block=0;block<3;++block) {
                const bool mesh=block==1,solid=block==2;
                const auto& part=solid?wall:fluid;
                const int layers=solid?(side>0?2:0):mesh&&side>0?2:3;
                for(int w=solid?1:0;w<layers;++w) for(Index v=0;v<stations;++v) for(int u=0;u<3;++u) {
                    const auto a=3*stations*w+3*v+u;
                    const int sector=(2*side+u)%8;
                    const bool trace=side>=0&&!solid&&w==2;
                    const bool seam=sector==0||sector==2;
                    const bool opening=u==1&&v>0&&std::find(mouth.begin(),mouth.end(),v-1)!=mouth.end();
                    Index base=v*width;
                    if(side<0||w==0) {
                        const int core=side<0?3*w+u:edge[side][u];
                        base+=mesh?36+3*core:4*core;
                    } else if(solid) base+=160+3*(sector==0?0:sector-1);
                    else if(trace) base+=mesh?151+3*u:119+4*sector;
                    else base+=mesh?95+3*sector:63+4*sector;
                    for(int d=0;d<(block==0?4:3);++d) {
                        const auto row=base+d;
                        const char* field=d==3?"pressure":mesh?"mesh":solid||(trace&&sector!=1)?"solid":"fluid";
                        const bool pin=d!=3&&(v==0||(v+1==stations&&(mesh||solid||trace))||
                            ((trace||solid)&&seam)||(trace&&side==0&&(mesh||!opening)));
                        add(row,part,a,field,pin,v==0&&block==0&&d==2?speed[3*w+u]:0.);
                        if(trace&&side==2&&u==1&&v==10&&d<3) wall_probe[d]=row;
                    }
                }
            }
            port(inlet,fluid,1,false);
            port(outlets[0],fluid,1,true);
        }

        // Match all nine root controls to existing roof rows. At the rim
        // velocity vanishes. Pressure, free center velocity and momentum
        // pass through unchanged. Every branch ALE coefficient is fixed.
        for(Index k=0;k<mouth.size();++k) {
            const auto p=branch(roof,k);
            patches.emplace_back(p);
            rows.emplace_back().reserve(patches.back().size());
            for(bool mesh:{false,true}) for(Index a=0;a<27;++a) {
                const auto u=a%3,v=a/3%3;
                const Index base=a<9?(mouth[k]+v)*width+(mesh?151+3*u:119+4*u):
                    stations*width+7*(18*k+a-9)+(mesh?4:0);
                for(int d=0;d<(mesh?3:4);++d)
                    add(base+d,p,a,d==3?"pressure":mesh?"mesh":a<9&&u!=1?"solid":"fluid",
                        mesh||(d!=3&&(u!=1||v!=1)));
            }
            port(outlets[k+1],p,2,true);
        }
        // One coefficient per shared port row, retaining all face contributions.
        auto merge=[](Weights& weights) {
            std::map<Index,double> sum;
            for(const auto& [i,w]:weights) sum[i]+=w;
            weights.assign(sum.begin(),sum.end());
        };
        merge(inlet);
        merge(outlets[0]);
        for(Index i=0;i<patches.size();++i)
            if(rows[i].size()!=patches[i].size()) throw std::logic_error("Invalid branched arch map");
        for(Index row=0;row<fields.size();++row) {
            if(!fields[row]) throw std::logic_error("Missing branched arch row");
            if(fixed[row]) {
                constraints.push_back(row);
                profile.push_back(value[row]);
            }
        }
    }
};
} // namespace eonsim::iga::aorta
