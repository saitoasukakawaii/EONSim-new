#include "nurbs_branched.hpp"
#include <iostream>
#include <set>

namespace {
using namespace eonsim::iga;
using Arch=aorta::Branched;
using Index=Arch::Index;
using Point=std::array<double,3>;
using Vector=std::vector<double>;
const double pi=std::acos(-1.);
void check(bool ok,const char* reason) { if(!ok) throw std::runtime_error(reason); }
void near(double a,double b) { check(std::abs(a-b)<2.e-12,"Incorrect NURBS geometry or port integral"); }

// Physical angle on the original rational quarter circles, independent
// of the inserted knots and of the port quadrature.
double angle(double v) {
    const double quadrant=v<2.?0.:1.,s=v-1.-quadrant;
    const double h=std::sqrt(2.)*s*(1.-s);
    return quadrant*pi/2.+std::atan2(s*s+h,(1.-s)*(1.-s)+h);
}

// A common axial mouth velocity perturbation must reach
// the interiors of both volumes. Check the assembled mouth momentum by FD.
void momentum(const Arch& g,Index k,Point normal) {
    const auto& slots=g.rows.at(5+k);
    const auto plane=g.n*(g.elastic?g.branch_stations:g.n);
    const auto off=4*(1+(g.elastic?plane:g.n)); // A free basis at the opening.
    Vector dx(g.fields.size());
    for(int i=0;i<3;++i) dx[slots.at(off+i)]=normal[i];
    const double h=1.e-6;
    Point jv{},fd{};
    for(Index b:{Index{1},5+k}) {
        const auto& patch=g.patches.at(b);
        const auto& map=g.rows.at(b);
        const auto previous=patch.rest();
        Vector dir,plus,minus;
        for(auto row:map) {
            dir.push_back(dx[row]);
            plus.push_back(h*dx[row]);
            minus.push_back(-h*dx[row]);
        }
        const auto y=patch.linearize({},previous,previous.state).apply(dir);
        const auto pos=patch.residual({},previous,plus),neg=patch.residual({},previous,minus);
        const Index center=b==1?g.n*((g.n-2)*g.stations+g.root(k)+1)+1:plane+g.n+1;
        double transfer=0.;
        for(int d=0;d<4;++d) transfer+=std::abs(y[4*center+d]);
        check(transfer>1.e-8,"Disconnected branch momentum");
        for(Index i=0;i<map.size();++i) for(int d=0;d<3;++d) if(map[i]==slots[off+d]) {
            jv[d]+=y[i];
            fd[d]+=(pos[i]-neg[i])/(2.*h);
        }
    }
    for(int d=0;d<3;++d)
        check(std::abs(fd[d]-jv[d])<1.e-8*(1.+std::abs(fd[d])),"Incorrect junction tangent");
}

// The two clamped roof edges are the only mixed velocity identifications.
// There the neighboring wall supplies zero motion and the separate roof
// mesh slots are also fixed. All other shared rows must match in kind.
void seams(const Arch& g,const std::set<Index>& fixed) {
    enum { fluid=1,pressure=2,mesh=4,solid=8 };
    std::vector<int> role(g.fields.size());
    for(Index b=0;b<g.patches.size();++b) {
        const auto nf=g.patches[b].fluid_controls(),inner=nf-g.patches[b].trace_controls();
        for(Index i=0;i<g.rows[b].size();++i) {
            const auto row=g.rows[b][i];
            const int kind=i<4*nf?(i%4==3?pressure:i<4*inner?fluid:solid):
                                  (i<4*nf+3*inner?mesh:solid);
            role[row]|=kind;
            if(b>=5&&kind==mesh) {
                const auto a=(i-4*nf)/3;
                const auto m=g.branch_stations;
                const Index i0=a%g.n,i1=a/g.n%m,i2=a/(g.n*m);
                const bool boundary=i0==0||i0+1==g.n||i1==0||i1+1==m||i2==0||i2+1==g.n;
                check(bool(fixed.count(row))==(!g.elastic||boundary),"Wrong branch ALE constraint");
            }
        }
    }
    Index shared=0;
    for(Index row=0;row<role.size();++row) {
        const int kind=role[row];
        if(kind==(fluid|solid)) {
            check(fixed.count(row),"Mobile velocity shared by a rigid and flexible trace");
            ++shared;
        } else check(kind==fluid||kind==pressure||kind==mesh||kind==solid,"Mixed arch fields");
    }
    check(shared==6*g.stations,"Incorrect rigid-wall seam extent");
    const auto n=g.n,nt=n*g.stations,nf=nt*n;
    for(Index v=0;v<g.stations;++v) for(Index u=0;u<n;++u) {
        const auto a=nf-nt+n*v+u;
        const auto edge=u==0||u+1==n;
        const auto section=v/(n-1);
        const bool open=!edge&&v%(n-1)!=0&&(section==2||section==4||section==6);
        for(Index d=0;d<3;++d) {
            const auto row=g.rows[1][4*a+d];
            check(bool(fixed.count(row))==!open,"Blocked opening or leak through the roof");
            check(fixed.count(g.rows[1][4*nf+3*a+d]),"Moving arch roof");
            if(!edge) continue;
            const auto& wall=g.rows[u==0?4:2];
            const auto b=n*v+n-1-u;
            check(row==wall[4*(nf-nt+b)+d],"Disconnected lateral wall");
            for(Index w=0;w<g.trunk_layers;++w)
                check(fixed.count(wall[4*nf+3*(nf-nt+w*nt+b)+d]),"Unclamped lateral wall");
        }
    }
}

// Independently check the inserted fractions and all untouched knots,
// including the linear through-thickness direction of the solid.
void knots(const Patch& coarse,const Patch& actual,std::array<Index,3> intervals) {
    check(actual.degree==coarse.degree,"Unexpected polynomial degree change");
    for(int d=0;d<3;++d) {
        const auto& t=coarse.knots[d];
        Vector expected{t.front()};
        for(Index j=1;j<t.size();++j) {
            if(t[j]>t[j-1]) for(Index i=1;i<intervals[d];++i) {
                const double r=double(i)/intervals[d];
                expected.push_back((1.-r)*t[j-1]+r*t[j]);
            }
            expected.push_back(t[j]);
        }
        check(expected==actual.knots[d],"Incorrect uniform knot bisection");
    }
}

// Equal-thickness layers in homogeneous coordinates. Neither the inner
// trace nor the outer boundary may shift with the number of layers.
void depth(const Patch& wall,Index layers) {
    const auto shape=wall.shape();
    const Index nt=shape[0]*shape[1];
    check(shape[2]==layers+1,"Incorrect layer count");
    for(Index k=0;k<=layers;++k) {
        const double r=double(k)/layers;
        near(wall.knots[2][k+1],r);
        for(Index a=0;a<nt;++a) {
            near(wall.weights[k*nt+a],wall.weights[a]);
            for(int d=0;d<3;++d) near(wall.control[k*nt+a][d],
                (1.-r)*wall.control[a][d]+r*wall.control[layers*nt+a][d]);
        }
    }
}

// Positive weights keep each patch in its angular wedge. Check samples
// outside the main lumen and (for panels) clear of the adjacent solid.
void exterior(const Patch& p,double lo,double hi,bool solid) {
    for(const auto& q:p.control) {
        const auto theta=std::atan2(q[2],q[0]);
        check(theta>=lo-1.e-12&&theta<=hi+1.e-12,"Overlapping branch wedge");
    }
    for(const auto& span:make_spans(p)) {
        std::array<std::vector<Sample>,3> xyz;
        for(int d=0;d<3;++d) {
            Vector c;
            for(auto i:span.indices()) c.push_back(p.control[i][d]);
            span.evaluate(c,xyz[d]);
        }
        for(Index i=0;i<span.weights().size();++i) {
            const double r=std::hypot(xyz[0][i].value,xyz[2][i].value)-aorta::bend;
            const double y=xyz[1][i].value;
            check(std::hypot(r,y)>1.,"Branch sample inside the main lumen");
            if(solid) check(r>y&&y>0.,"Branch wall crosses the arch wall");
        }
    }
}

// A single shared panel velocity drives the adjacent fluid, harmonic
// extension and outer solid. Check all three against the moving residual.
void panel(const Arch& g,Index k,const Patch& p,const std::set<Index>& fixed,double lo,double hi) {
    const auto n=g.n,m=g.branch_stations,nt=n*m,nf=n*nt;
    const auto& patch=g.patches[5+k];
    const auto& map=g.rows[5+k];
    const auto wall=g.branch_wall(p);
    const auto parent=g.trunk_wall(1);
    exterior(wall,lo,hi,true);
    depth(wall,g.panel_layers);
    const auto old=patch.rest();
    check(patch.trace_controls()==nt&&old.displacement.size()==nt*(g.panel_layers+1),"Wrong branch wall shape");
    const Index bulk=4*nf+3*(nf-nt);
    for(Index a=0;a<wall.control.size();++a) {
        const auto i=a%n,j=a/n%m,b=nf-nt+a%nt;
        near(wall.weights[a],p.weights[b]);
        for(Index d=0;d<3;++d) {
            const double depth=Arch::panel_thickness*(a/nt)/g.panel_layers;
            if(a<nt) near(wall.control[a][d],p.control[b][d]);
            if(j+1==m) near(wall.control[a][d],p.control[b][d]+(d==1?depth:0.));
            if(j==0) {
                const auto inner=n*(g.root(k)+i),outer=inner+n*g.stations*g.trunk_layers;
                const double s=depth/aorta::thickness;
                near(wall.control[a][d],(1.-s)*parent.control[inner][d]+s*parent.control[outer][d]);
            }
            const auto row=map[a<nt?4*b+d:bulk+3*(a-nt)+d];
            check(std::string_view(g.fields[row])=="solid"&&
                  bool(fixed.count(row))==(i==0||j==0||i+1==n||j+1==m),"Unclamped panel rim");
        }
    }
    double sum=0.;
    Point measured{},expected{};
    for(auto [row,w]:g.branch_weights[k]) {
        const auto it=std::find(map.begin(),map.end(),row);
        const Index slot=it-map.begin();
        check(slot>=4*(nf-nt)&&slot<4*nf&&slot%4==1&&w>0.,"Invalid branch probe");
        sum+=w;
        for(int d=0;d<3;++d) measured[d]+=w*p.control[slot/4][d];
    }
    near(sum,1.);
    // Independent Bernstein evaluation at (+y face, 1/2, 1/2) in the
    // original axes before reorientation and knot insertion.
    const auto base=Arch::branch(Arch::trunk(0),k);
    sum=0.;
    for(Index j=0;j<3;++j) for(Index i=0;i<3;++i) {
        const Index a=2+3*i+9*j;
        const double w=base.weights[a]*(i==1?2.:1.)*(j==1?2.:1.);
        sum+=w;
        for(int d=0;d<3;++d) expected[d]+=w*base.control[a][d];
    }
    for(int d=0;d<3;++d) near(measured[d],expected[d]/sum);
    const Index shared=4*(nf-nt+n+1)+1;
    Vector dx(patch.size()),plus(dx),minus(dx);
    constexpr double h=1.e-6;
    dx[shared]=1.;
    plus[shared]=h;
    minus[shared]=-h;
    const auto y=patch.linearize({},old,old.state).apply(dx);
    const auto up=patch.residual({},old,plus),down=patch.residual({},old,minus);
    std::array<double,3> transfer{};
    for(Index i=0;i<y.size();++i) {
        check(std::abs((up[i]-down[i])/(2*h)-y[i])<1.e-8*(1.+std::abs(y[i])),
              "Incorrect moving branch tangent");
        if(fixed.count(map[i])) continue;
        if(i<4*(nf-nt)) transfer[0]+=std::abs(y[i]);
        if(i>=4*nf) transfer[i<bulk?1:2]+=std::abs(y[i]);
    }
    for(double v:transfer) check(v>1.e-8,"Disconnected branch panel action");
}

void verify(int level,bool elastic,Index count,Index pinned,
            int trunk=-1,int panel_level=-1,int axial_level=-1) {
    const Arch g(elastic?4:0,level,elastic,trunk,panel_level,axial_level);
    const Index n=g.n,m=g.branch_stations,joint=1+level;
    check(g.patches.size()==8&&g.fields.size()==count&&g.constraints.size()==pinned,"Branched layout");
    check(g.trunk_layers==Index(1<<(trunk<0?level:trunk))&&
          g.panel_layers==Index(1<<(panel_level<0?level:panel_level))&&
          m==2+Index(1<<(axial_level<0?level:axial_level)),"Invalid refinement override");
    const std::set<Index> fixed(g.constraints.begin(),g.constraints.end());
    seams(g,fixed);
    for(int side=-1;side<4;++side) {
        const auto fluid=g.reference(side);
        knots(Arch::trunk(side),fluid,{joint,joint,joint});
        if(side>0) {
            const auto wall=g.trunk_wall(side);
            knots(Arch::trunk(side,true),wall,{joint,joint,g.trunk_layers});
            depth(wall,g.trunk_layers);
            check(g.patches[side+1].rest().displacement.size()==wall.control.size(),
                  "Incorrect solid thickness refinement");
        }
    }
    for(const auto& axis:g.crown_weights) {
        double sum=0.;
        for(auto [id,w]:axis) {
            check(!fixed.count(id)&&std::string_view(g.fields[id])=="solid","Fixed wall probe");
            sum+=w;
        }
        near(sum,1.);
    }
    Vector inlet(g.fields.size());
    for(Index j=0;j<g.constraints.size();++j) inlet[g.constraints[j]]=g.profile[j];
    std::set<Index> visited;
    double area=0.,flow=0.;
    for(auto [i,w]:g.inlet) {
        check(fixed.count(i)&&visited.insert(i).second,"Invalid inlet");
        area+=w;
        flow+=inlet[i]*w;
    }
    near(area,-pi);
    check(std::abs(flow+1.57181298452)<1.e-10,"Branched arch inlet profile changed");
    area=0.;
    Index free=0;
    for(auto [i,w]:g.outlets.front()) {
        check(visited.insert(i).second,"Repeated terminal row");
        area+=w;
        if(!fixed.count(i)) ++free;
    }
    near(area,-pi);
    check(free==(level?40:17),"Blocked descending outlet");

    const auto roof=g.reference(0);
    const auto& parent=g.rows.at(1);
    constexpr double intervals[3][2]={{1.55,1.70},{1.85,2.},{2.15,2.30}};
    std::cout<<"nurbs_branched rows="<<g.fields.size()<<" inlet_flux="<<flow;
    for(Index k=0;k<3;++k) {
        const auto p=g.fluid_reference(5+k);
        const int axial=elastic?1:2;
        // All three reference axes of the coarse branches are quadratic
        // with the same clamped knots. Check the physical axis order below.
        const auto canonical=g.branch_reference(roof,k);
        std::array<Index,3> splits{joint,joint,joint};
        splits[axial]=m-2;
        knots(Arch::branch(Arch::trunk(0),k),p,splits);
        for(Index a=0;a<n*n*m;++a) {
            const Index b=elastic?(a/n%n+n*(a/(n*n)+m*(a%n))):a;
            check(p.control[b]==canonical.control[a]&&p.weights[b]==canonical.weights[a],
                  "Reorientation changed the branch");
        }
        const auto& rows=g.rows[5+k];
        const auto start=g.root(k);
        const auto lo=angle(intervals[k][0]),hi=angle(intervals[k][1]);
        const Point normal{std::cos(.5*(lo+hi)),0.,std::sin(.5*(lo+hi))};
        near(roof.knots[1][start+2],intervals[k][0]);
        near(roof.knots[1][start+n],intervals[k][1]);
        for(Index a=0;a<n*n;++a) {
            const auto b=n*((n-1)*g.stations+start+a/n)+a%n;
            const bool rim=a%n==0||a%n==n-1||a/n==0||a/n==n-1;
            const auto local=elastic?a/n+n*m*(a%n):a;
            check(p.control[local]==roof.control[b]&&p.weights[local]==roof.weights[b],"Gap in branch mouth");
            for(Index d=0;d<4;++d) {
                const auto row=rows[4*local+d];
                check(row==parent[4*b+d],"Disconnected velocity or pressure trace");
                check(bool(fixed.count(row))==(rim&&d!=3),"Wrong mouth rim conditions");
            }
            for(Index d=0;d<3;++d) {
                const auto mesh=parent[4*n*n*g.stations+3*b+d];
                check(fixed.count(mesh),"Moving branch opening");
                if(elastic&&a%n==n-1) continue; // Clamped panel eliminates independent mesh slot.
                check(rows[4*n*n*m+3*local+d]==mesh,"Disconnected ALE trace");
            }
        }
        exterior(p,lo,hi,false);
        if(elastic) panel(g,k,p,fixed,lo,hi);

        // The opening is part of a torus with angles [-pi/4,pi/4] and
        // [lo,hi]. Its area projected onto the bisector determines the
        // planar outlet area after tapering both tangential directions.
        const auto projected=(std::sqrt(2.)*aorta::bend+pi/4.+.5)*2.*std::sin(.5*(hi-lo));
        Point bottom{},top{};
        for(auto [i,w]:fixed_flux_weights(p,axial,false)) bottom[i%4]+=w;
        double free_flux=0.;
        for(auto [i,w]:g.outlets[k+1]) {
            check(visited.insert(i).second,"Overlapping outlet rows");
            const auto it=std::find(rows.begin(),rows.end(),i);
            const auto j=static_cast<Index>(it-rows.begin());
            const auto layer=elastic?(j/4)/n%m:(j/4)/(n*n);
            check(layer==m-1&&j<4*n*n*m&&j%4!=3,"Nonterminal velocity slot");
            top[j%4]+=w;
            if(!fixed.count(i)) free_flux+=w*normal[j%4];
        }
        check(free_flux>1.e-3,"Blocked branch outlet");
        const auto expected=projected*Arch::taper[k]*Arch::taper[k];
        for(int d=0;d<3;++d) {
            near(bottom[d],-normal[d]*projected);
            near(top[d],normal[d]*expected);
        }
        momentum(g,k,normal);
        std::cout<<" branch_"<<k+1<<"_area="<<expected;
    }
    std::cout<<'\n';
}
} // namespace

int main() {
    verify(0,false,3817,966);
    verify(1,false,12208,2232);
    verify(0,true,3844,966);
    verify(1,true,12388,2232);
    // Independent thickness refinements, non-cubic branch nets and an
    // override coarser than the parent in the flow direction.
    verify(0,true,4243,1110,1);
    verify(0,true,4087,1182,0,2);
    verify(0,true,8338,3234,3,3,2);
    verify(1,true,11068,1728,0,0,0);
    verify(1,false,11872,1980,1,-1,0);
    for(int bad:{-2,4}) for(int axis=0;axis<3;++axis) {
        bool rejected=false;
        try { Arch g(0,0,true,axis==0?bad:0,axis==1?bad:0,axis==2?std::min(3,bad):0); }
        catch(const std::invalid_argument&) { rejected=true; }
        check(rejected,"Invalid refinement level accepted");
    }
}
