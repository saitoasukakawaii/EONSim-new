#pragma once
/** Synthetic three-branch extension of the arch fixture. The outer sector
 * is a stationary roof with three open mouths. The other three sectors
 * have deformable solid walls clamped at the roof edges and the two ends.
 * Optionally add a deformable +y panel to each otherwise rigid branch.
 */
#include "nurbs_aorta.hpp"
#include "eonsim/nurbs_port.hpp"
#include <algorithm>
#include <map>

namespace eonsim::iga::aorta {

struct Branched {
    using Index=std::size_t;
    using Weights=std::vector<std::pair<Index,double>>;
    // Keep the original coarse numbering. Bisection adds one control per
    // nonempty interval, including the nine axial spans of the main vessel.
    int level;
    bool elastic;
    Index n,trunk_layers,panel_layers,branch_stations,mouth_width,stations,ring,inner,width;
    static constexpr std::array<Index,3> mouth{4,8,12};
    static constexpr std::array<double,3> taper{.55,.42,.46};
    std::vector<FsiPatch> patches;
    std::vector<std::vector<Index>> rows;
    std::vector<const char*> fields;
    std::vector<Index> constraints;
    std::vector<double> profile;
    std::array<Weights,4> outlets; // Main descending end followed by the three side branches.
    Weights inlet;                 // Signed outward, like all four outlets.
    std::array<Weights,3> crown_weights; // Physical inner-bend point (0,0,2), xyz components.

    std::array<Weights,3> branch_weights; // +y displacement at each panel's parametric center.
    static constexpr double panel_thickness=.5*thickness;

    // Count ordinary and open arcs separately, including when a mouth
    // has fewer subdivisions than the surrounding arch.
    Index root(Index k) const { return (mouth.at(k)/2-k)*(n-1)+k*(mouth_width-1); }
    Index crown() const { return 3*(n-1)+2*(mouth_width-1); }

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
        if(roof.shape()!=std::array<Index,3>{3,19,3} ||
           v[start+1]!=v[start+2]||v[start+2]>=v[start+3]||v[start+3]!=v[start+4])
            throw std::logic_error("Invalid branch root knot interval");
        const Index root=6*19+3*start;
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

    // Split a single [0,1] interval in homogeneous coordinates.
    static Patch uniform(Patch p,int axis,Index count,std::vector<double>* speed=nullptr) {
        if(count==1) return p;
        std::vector<double> knots;
        for(Index i=1;i<count;++i) knots.push_back(double(i)/count);
        return insert_knots(p,axis,knots,speed);
    }

    // All five fluid blocks and the three solid sectors share the same
    // axial knot vector. Only the three arcs supporting open mouths take
    // the transverse branch subdivision instead of the parent setting.
    Patch refine(Patch p,Index count,std::vector<double>* speed=nullptr) const {
        p=uniform(std::move(p),0,n-2,speed);
        const auto& t=p.knots[1];
        std::vector<double> knots;
        for(Index i=2;i+1<t.size();++i) if(t[i+1]>t[i]) {
            const bool open=std::find(mouth.begin(),mouth.end(),i-2)!=mouth.end();
            const Index parts=(open?mouth_width:n)-2;
            for(Index j=1;j<parts;++j) {
                const double s=double(j)/parts;
                knots.push_back((1.-s)*t[i]+s*t[i+1]);
            }
        }
        if(!knots.empty()) p=insert_knots(p,1,knots,speed);
        return uniform(std::move(p),2,count,speed);
    }

    Patch trunk_wall(int side) const { return refine(trunk(side,true),trunk_layers); }

    // Sector -1 is the core. Prolong the inlet extension in homogeneous
    // coordinates so that matching geometry also has the same velocity.
    Patch reference(int side,std::vector<double>* speed=nullptr) const {
        auto p=trunk(side);
        if(speed) {
            speed->assign(p.control.size(),0.);
            const auto data=aorta::inlet(side);
            for(Index w=0;w<3;++w) for(Index u=0;u<3;++u)
                (*speed)[3*p.shape()[1]*w+u]=data[3*w+u];
        }
        return refine(std::move(p),n-2,speed);
    }

    Patch branch_reference(const Patch& roof,Index k) const {
        auto p=uniform(branch(trunk(0),k),0,n-2);
        p=uniform(std::move(p),1,mouth_width-2);
        p=uniform(std::move(p),2,branch_stations-2);
        // A normalized root span and its non-unit parent can round the
        // midpoint differently. Share one homogeneous trace after checking.
        for(Index a=0;a<n*mouth_width;++a) {
            const Index b=n*((n-1)*stations+root(k)+a/n)+a%n;
            for(int d=0;d<3;++d)
                if(std::abs(p.control.at(a)[d]-roof.control.at(b)[d])>1.e-13)
                    throw std::logic_error("Incompatible branch root geometry");
            if(std::abs(p.weights[a]-roof.weights[b])>1.e-13)
                throw std::logic_error("Incompatible branch root weights");
            p.control[a]=roof.control[b];
            p.weights[a]=roof.weights[b];
        }
        return p;
    }

    // FsiPatch couples only w-max. A cyclic permutation (v,w,u)
    // puts the +y flank there while preserving orientation. The inlet
    // and outlet of the reoriented branch are now on v-min and v-max.
    Patch fluid_reference(Index index) const {
        if(index<5) return reference(static_cast<int>(index)-1);
        const auto p=branch_reference(reference(0),index-5);
        if(!elastic) return p;
        Patch rotated;
        for(int d=0;d<3;++d) {
            rotated.degree[d]=p.degree[(d+1)%3];
            rotated.knots[d]=p.knots[(d+1)%3];
        }
        for(Index u=0;u<n;++u) for(Index w=0;w<branch_stations;++w) for(Index v=0;v<mouth_width;++v) {
            const auto i=u+n*(v+mouth_width*w);
            rotated.control.push_back(p.control[i]);
            rotated.weights.push_back(p.weights[i]);
        }
        return rotated;
    }

    // Extrude along the parent wall radius at the root to meet its clamped
    // seam without overlap, and along +y at the tip. Axial weights are
    // constant, so Greville values reproduce this linear variation exactly.
    Patch branch_wall(const Patch& fluid) const {
        Patch wall;
        wall.degree={2,2,1};
        wall.knots={fluid.knots[0],fluid.knots[1],{0.,0.,1.,1.}};
        const auto start=fluid.control.size()-mouth_width*branch_stations;
        const auto& t=fluid.knots[1];
        for(double h:{0.,panel_thickness}) for(Index i=start;i<fluid.control.size();++i) {
            auto point=fluid.control[i];
            const auto j=(i-start)/mouth_width;
            const double s=.5*(t[j+1]+t[j+2]),radial=(1.-s)*h*std::sqrt(.5);
            const auto& root_point=fluid.control[start+(i-start)%mouth_width];
            for(int d:{0,2}) point[d]+=radial*root_point[d]/(bend+std::sqrt(.5));
            point[1]+=radial+s*h;
            wall.control.push_back(point);
            wall.weights.push_back(fluid.weights[i]);
        }
        return uniform(std::move(wall),2,panel_layers);
    }

private:
    static Index section_width(int level) {
        if(level<0||level>1) throw std::invalid_argument("Expected branched arch level 0 or 1");
        return 3+level;
    }

    static Index subdivisions_for(int value,int fallback,int maximum) {
        if(value==-1) value=fallback;
        if(value<0||value>maximum) throw std::invalid_argument("Invalid branch refinement level");
        return Index{1}<<value;
    }

    // Per station: core and interior fluid rings (7 slots per site),
    // interface u,p, rigid roof ALE and the outer solid layers. The open
    // wall arc includes its two end points on the clamped seams.
    Index trunk_base(int side,Index u,Index w,Index sector,bool mesh,bool solid) const {
        const auto core=n*n;
        if(side<0||w==0) {
            const Index edge[]={core-1-u*n,n-1-u,u*n,core-n+u};
            const auto i=side<0?n*w+u:edge[side];
            return mesh?4*core+3*i:4*i;
        }
        if(solid) {
            const auto angular=sector==0?0:sector-(n-2);
            return 7*inner+4*ring+3*n+3*((w-1)*(ring-n+2)+angular);
        }
        if(w+1==n) return 7*inner+(mesh?4*ring+3*u:4*sector);
        const auto i=(w-1)*ring+sector;
        return 7*core+(mesh?4*(inner-core)+3*i:4*i);
    }

    bool opening(Index u,Index v) const {
        if(u==0||u+1==n) return false;
        for(Index k=0;k<mouth.size();++k)
            if(v>root(k)&&v<root(k)+mouth_width-1) return true;
        return false;
    }

    static double midpoint(Index u,Index count) {
        // Bernstein at 1/2 or the two active splines at the inserted knot.
        return count==3?(u==1?.5:.25):(u+1==count/2||u==count/2?.5:0.);
    }

    void probe(const Patch& p,const std::vector<Index>& map) {
        double sum=0.;
        std::array<double,3> point{};
        for(Index u=0;u<n;++u) {
            const auto a=n*((n-1)*stations+crown())+u;
            const double b=midpoint(u,n);
            if(!b) continue;
            const double w=b*p.weights[a];
            sum+=w;
            for(int d=0;d<3;++d) {
                crown_weights[d].emplace_back(map.at(4*a+d),w);
                point[d]+=w*p.control[a][d];
            }
        }
        if(!(sum>0.)||std::abs(point[0]/sum)>1.e-13||std::abs(point[1]/sum)>1.e-13||
           std::abs(point[2]/sum-(bend-1.))>1.e-13)
            throw std::logic_error("Moving reference crown probe");
        for(auto& weights:crown_weights) for(auto& entry:weights) entry.second/=sum;
    }

    Index branch_rows() const {
        // Shared mouths add no rows. At the trace, omit independent
        // mesh slots and add each non-interface layer of the wall.
        const auto sites=n*mouth_width*(branch_stations-1);
        const auto mesh=mouth_width*(n-1)*(branch_stations-1);
        return elastic?4*sites+3*mesh+3*mouth_width*branch_stations*panel_layers:7*sites;
    }

    void panel_probe(Index k,const Patch& p) {
        double sum=0.;
        const auto nt=mouth_width*branch_stations;
        for(Index i=0;i<nt;++i) {
            const auto a=p.control.size()-nt+i;
            const double w=midpoint(i%mouth_width,mouth_width)*midpoint(i/mouth_width,branch_stations)*p.weights[a];
            if(w==0.) continue;
            branch_weights[k].emplace_back(rows.back().at(4*a+1),w);
            sum+=w;
        }
        for(auto& entry:branch_weights[k]) entry.second/=sum;
    }

public:
    // -1 retains the original joint refinement. The two thickness levels
    // split the solid layers only. The axial level splits each branch from
    // mouth to outlet, maintaining its fluid/solid trace and root geometry.
    // The mouth level also splits the corresponding axial arcs of the trunk.
    explicit Branched(int fluid_min_rule=0,int refinement=0,bool flexible=false,
                      int trunk_level=-1,int panel_level=-1,int axial_level=-1,int mouth_level=-1)
        :level(refinement),elastic(flexible),n(section_width(level)),
         trunk_layers(subdivisions_for(trunk_level,level,3)),
         panel_layers(subdivisions_for(panel_level,level,3)),
         branch_stations(2+subdivisions_for(axial_level,level,2)),
         mouth_width(2+subdivisions_for(mouth_level,level,2)),
         stations(1+6*(n-1)+3*(mouth_width-1)),ring(4*(n-1)),inner(n*n+ring*(n-2)),
         width(7*inner+4*ring+3*n+3*trunk_layers*(ring-n+2)),
         fields(stations*width+3*branch_rows(),nullptr) {
        std::vector<std::array<double,4>> site(fields.size());
        std::vector<bool> fixed(fields.size());
        std::vector<double> value(fields.size());
        auto add=[&](Index row,const Patch& p,Index a,const char* field,bool pin,double bc=0.) {
            const auto& q=p.control.at(a);
            const std::array<double,4> point{q[0],q[1],q[2],p.weights.at(a)};
            const auto same=[](double x,double y){return std::abs(x-y)<1.e-13;};
            if(fields.at(row)&&(std::string_view(fields[row])!=field||
                               !std::equal(point.begin(),point.end(),site[row].begin(),same)||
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

        const auto nt=stations*n;
        for(int side=-1;side<4;++side) {
            std::vector<double> speed;
            const auto fluid=reference(side,&speed);
            const auto wall=side>0?trunk_wall(side):Patch{};
            if(side>0) patches.emplace_back(fluid,wall,fluid_min_rule);
            else patches.emplace_back(fluid,fluid_min_rule);
            rows.emplace_back().reserve(patches.back().size());
            for(int block=0;block<3;++block) {
                const bool mesh=block==1,solid=block==2;
                const auto& part=solid?wall:fluid;
                const auto count=part.control.size()-(mesh&&side>0?nt:0);
                for(Index a=solid?nt:0;a<count;++a) {
                    const auto u=a%n,v=a/n%stations,w=a/nt;
                    const auto sector=side<0?0:((n-1)*side+u)%ring;
                    const bool trace=side>=0&&!solid&&w+1==n;
                    const bool seam=sector==0||sector==n-1;
                    const bool wall_row=solid||(trace&&(side>0||seam));
                    const Index base=v*width+trunk_base(side,u,w,sector,mesh,solid);
                    const bool pin=v==0||(v+1==stations&&(mesh||solid||trace))||
                        ((trace||solid)&&seam)||(trace&&side==0&&(mesh||!opening(u,v)));
                    for(int d=0;d<(block==0?4:3);++d) {
                        const char* field=d==3?"pressure":mesh?"mesh":wall_row?"solid":"fluid";
                        add(base+d,part,a,field,d!=3&&pin,v==0&&block==0&&d==2?speed[a]:0.);
                    }
                }
            }
            if(side==2) probe(fluid,rows.back());
            port(inlet,fluid,1,false);
            port(outlets[0],fluid,1,true);
        }

        // Match each root trace to the roof. The clamped panel edge
        // inherits the roof velocity, with no independent branch ALE rows.
        for(Index k=0;k<mouth.size();++k) {
            const auto p=fluid_reference(5+k);
            const auto wall=elastic?branch_wall(p):Patch{};
            if(elastic) patches.emplace_back(p,wall,fluid_min_rule);
            else patches.emplace_back(p,fluid_min_rule);
            rows.emplace_back().reserve(patches.back().size());
            const auto trace_size=mouth_width*branch_stations;
            auto next=stations*width+k*branch_rows();
            for(bool mesh:{false,true}) {
                const auto count=p.control.size()-(mesh&&elastic?trace_size:0);
                for(Index a=0;a<count;++a) {
                    // Use the original axes to identify the opening and walls.
                    const auto u=elastic?a/trace_size:a%n,v=elastic?a%mouth_width:a/n%mouth_width;
                    const auto w=elastic?a/mouth_width%branch_stations:a/(n*mouth_width);
                    const bool edge=u==0||u+1==n,trace=elastic&&u+1==n;
                    const bool rigid=u==0||v==0||v+1==mouth_width||(!elastic&&edge);
                    const bool pin=rigid||(mesh&&!elastic)||((mesh||trace)&&(w==0||w+1==branch_stations));
                    const bool solid=trace||(w==0&&edge);
                    Index base;
                    if(w==0) base=(root(k)+v)*width+trunk_base(0,u,n-1,u,mesh,false);
                    else if(!elastic) base=next+7*(a-n*mouth_width)+(mesh?4:0); // Original interleaving.
                    else { base=next; next+=mesh?3:4; }
                    for(int d=0;d<(mesh?3:4);++d)
                        add(base+d,p,a,d==3?"pressure":mesh?"mesh":solid?"solid":"fluid",d!=3&&pin);
                }
            }
            for(Index b=trace_size;b<wall.control.size();++b) {
                const auto i=b%mouth_width,j=b/mouth_width%branch_stations;
                const bool fixed_edge=i==0||i+1==mouth_width||j==0||j+1==branch_stations;
                for(int d=0;d<3;++d) add(next++,wall,b,"solid",fixed_edge);
            }
            if(elastic) panel_probe(k,p);
            port(outlets[k+1],p,elastic?1:2,true);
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
