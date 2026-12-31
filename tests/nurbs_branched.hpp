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
    // Keep the original coarse numbering. Bisection adds one control per
    // nonempty interval, including the nine axial spans of the main vessel.
    int level;
    Index n,stations,ring,inner,width;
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

    Index root(Index k) const { return mouth.at(k)*(n-1)/2; }
    Index crown() const { return 5*(n-1); }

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

    Patch refine(Patch p,std::vector<double>* speed=nullptr) const {
        if(level==0) return p;
        for(int d=0;d<3;++d) {
            const auto& t=p.knots[d];
            std::vector<double> mid;
            for(Index i=1;i<t.size();++i)
                if(t[i]>t[i-1]) mid.push_back((t[i]+t[i-1])*.5);
            p=insert_knots(p,d,mid,speed);
        }
        return p;
    }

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
        return refine(std::move(p),speed);
    }

    Patch branch_reference(const Patch& roof,Index k) const {
        auto p=refine(branch(trunk(0),k));
        // A normalized root span and its non-unit parent can round the
        // midpoint differently. Share one homogeneous trace after checking.
        for(Index a=0;a<n*n;++a) {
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

private:
    static Index section_width(int level) {
        if(level<0||level>1) throw std::invalid_argument("Expected branched arch level 0 or 1");
        return 3+level;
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
            if(v>root(k)&&v<root(k)+n-1) return true;
        return false;
    }

    void probe(const Patch& p,const std::vector<Index>& map) {
        double sum=0.;
        std::array<double,3> point{};
        for(Index u=0;u<n;++u) {
            const auto a=n*((n-1)*stations+crown())+u;
            // Quadratic Bernstein at 1/2 or two active splines at the
            // inserted central knot. Both are rationalized below.
            const double b=n==3?(u==1?.5:.25):(u==1||u==2?.5:0.);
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

public:
    explicit Branched(int fluid_min_rule=0,int refinement=0)
        :level(refinement),n(section_width(level)),stations(19+9*level),ring(4*(n-1)),
         inner(n*n+ring*(n-2)),width(7*inner+4*ring+3*n+3*(n-2)*(ring-n+2)),
         fields(stations*width+3*7*n*n*(n-1),nullptr) {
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
            const auto wall=side>0?refine(trunk(side,true)):Patch{};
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

        // Match each full root trace to existing roof rows. At the rim
        // velocity vanishes. Pressure, interior velocity and momentum
        // pass through unchanged. Every branch ALE coefficient is fixed.
        const auto roof=reference(0);
        for(Index k=0;k<mouth.size();++k) {
            const auto p=branch_reference(roof,k);
            patches.emplace_back(p,fluid_min_rule);
            rows.emplace_back().reserve(patches.back().size());
            for(bool mesh:{false,true}) for(Index a=0;a<p.control.size();++a) {
                const auto u=a%n,v=a/n%n;
                const bool on_root=a<n*n,edge=u==0||u+1==n,rim=edge||v==0||v+1==n;
                const Index base=on_root?(root(k)+v)*width+trunk_base(0,u,n-1,u,mesh,false):
                    stations*width+7*((n-1)*n*n*k+a-n*n)+(mesh?4:0);
                for(int d=0;d<(mesh?3:4);++d)
                    add(base+d,p,a,d==3?"pressure":mesh?"mesh":on_root&&edge?"solid":"fluid",
                        mesh||(d!=3&&rim));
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
