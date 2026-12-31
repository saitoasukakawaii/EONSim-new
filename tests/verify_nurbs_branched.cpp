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
void near(double a,double b) { check(std::abs(a-b)<2.e-12,"Incorrect signed NURBS port area"); }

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
    const auto off=4*(g.n+1); // A free basis function at u=v=1 in the root control grid.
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
        const Index center=b==1?g.n*((g.n-2)*g.stations+g.root(k)+1)+1:g.n*g.n+g.n+1;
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
            if(b>=5&&kind==mesh) check(fixed.count(row),"Moving branch ALE coefficient");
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
            for(Index w=0;w<n-2;++w)
                check(fixed.count(wall[4*nf+3*(nf-nt+w*nt+b)+d]),"Unclamped lateral wall");
        }
    }
}

// Independently check the inserted midpoints and all untouched knots,
// including the linear through-thickness direction of the solid.
void knots(const Patch& coarse,const Patch& actual,int level) {
    check(actual.degree==coarse.degree,"Unexpected polynomial degree change");
    for(int d=0;d<3;++d) {
        const auto& t=coarse.knots[d];
        Vector expected{t.front()};
        for(Index j=1;j<t.size();++j) {
            if(level&&t[j]>t[j-1]) expected.push_back(.5*(t[j]+t[j-1]));
            expected.push_back(t[j]);
        }
        check(expected==actual.knots[d],"Incorrect uniform knot bisection");
    }
}

void verify(int level) {
    const Arch g(0,level);
    const auto n=g.n;
    check(g.patches.size()==8&&g.fields.size()==(level?12208:3817)&&
          g.constraints.size()==(level?2232:966),"Branched layout");
    const std::set<Index> fixed(g.constraints.begin(),g.constraints.end());
    seams(g,fixed);
    for(int side=-1;side<4;++side) {
        const auto fluid=g.reference(side);
        knots(Arch::trunk(side),fluid,level);
        if(side>0) {
            const auto wall=g.refine(Arch::trunk(side,true));
            knots(Arch::trunk(side,true),wall,level);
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
        const auto p=g.branch_reference(roof,k);
        knots(Arch::branch(Arch::trunk(0),k),p,level);
        const auto& rows=g.rows[5+k];
        const auto start=g.root(k);
        const auto lo=angle(intervals[k][0]),hi=angle(intervals[k][1]);
        const Point normal{std::cos(.5*(lo+hi)),0.,std::sin(.5*(lo+hi))};
        near(roof.knots[1][start+2],intervals[k][0]);
        near(roof.knots[1][start+n],intervals[k][1]);
        for(Index a=0;a<n*n;++a) {
            const auto b=n*((n-1)*g.stations+start+a/n)+a%n;
            const bool rim=a%n==0||a%n==n-1||a/n==0||a/n==n-1;
            check(p.control[a]==roof.control[b]&&p.weights[a]==roof.weights[b],"Gap in branch mouth");
            for(Index d=0;d<4;++d) {
                const auto row=rows[4*a+d];
                check(row==parent[4*b+d],"Disconnected velocity or pressure trace");
                check(bool(fixed.count(row))==(rim&&d!=3),"Wrong mouth rim conditions");
            }
            for(Index d=0;d<3;++d) {
                const auto row=rows[4*n*n*n+3*a+d];
                check(row==parent[4*n*n*g.stations+3*b+d]&&fixed.count(row),"Disconnected ALE trace");
            }
        }
        // All controls lie in disjoint angular wedges. Positive rational
        // weights keep the whole branch in its wedge. Sample outside the
        // main lumen, with orientation certified at patch construction.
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
            for(Index i=0;i<span.weights().size();++i)
                check(std::hypot(std::hypot(xyz[0][i].value,xyz[2][i].value)-aorta::bend,xyz[1][i].value)>1.,
                      "Branch sample inside the main lumen");
        }

        // The opening is part of a torus with angles [-pi/4,pi/4] and
        // [lo,hi]. Its area projected onto the bisector determines the
        // planar outlet area after tapering both tangential directions.
        const auto projected=(std::sqrt(2.)*aorta::bend+pi/4.+.5)*2.*std::sin(.5*(hi-lo));
        Point bottom{},top{};
        for(auto [i,w]:fixed_flux_weights(p,2,false)) bottom[i%4]+=w;
        double free_flux=0.;
        for(auto [i,w]:g.outlets[k+1]) {
            check(visited.insert(i).second,"Overlapping outlet rows");
            const auto it=std::find(rows.begin(),rows.end(),i);
            const auto j=static_cast<Index>(it-rows.begin());
            check(j>=4*n*n*(n-1)&&j<4*n*n*n&&j%4!=3,"Nonterminal velocity slot");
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

int main() { verify(0); verify(1); }
