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
    const auto off=4*4; // u=v=1,w=0 on the branch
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
        const Index center=b==1?3*(Arch::stations+Arch::mouth[k]+1)+1:9+4;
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
    check(shared==6*Arch::stations,"Incorrect rigid-wall seam extent");
    const Index nt=3*Arch::stations;
    for(Index v=0;v<Arch::stations;++v) for(Index u=0;u<3;++u) {
        const auto a=2*nt+3*v+u;
        const bool open=u==1&&(v==5||v==9||v==13);
        for(Index d=0;d<3;++d) {
            const auto row=g.rows[1][4*a+d];
            check(bool(fixed.count(row))==!open,"Blocked opening or leak through the roof");
            check(fixed.count(g.rows[1][12*nt+3*a+d]),"Moving arch roof");
            if(u==1) continue;
            const auto& wall=g.rows[u==0?4:2];
            const auto edge=3*v+2-u;
            check(row==wall[4*(2*nt+edge)+d]&&fixed.count(wall[18*nt+3*edge+d]),
                  "Disconnected or unclamped lateral wall");
        }
    }
}

void verify() {
    const Arch g;
    check(g.patches.size()==8&&g.fields.size()==3817&&g.constraints.size()==966,"Branched layout");
    const std::set<Index> fixed(g.constraints.begin(),g.constraints.end());
    seams(g,fixed);
    for(auto id:g.wall_probe) check(!fixed.count(id)&&std::string_view(g.fields[id])=="solid","Fixed wall probe");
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
    check(free==17,"Blocked descending outlet");

    const auto roof=Arch::trunk(0);
    const auto& parent=g.rows.at(1);
    constexpr double intervals[3][2]={{1.55,1.70},{1.85,2.},{2.15,2.30}};
    std::cout<<"nurbs_branched rows="<<g.fields.size()<<" inlet_flux="<<flow;
    for(Index k=0;k<3;++k) {
        const auto p=Arch::branch(roof,k);
        const auto& rows=g.rows[5+k];
        const auto start=Arch::mouth[k];
        const auto lo=angle(intervals[k][0]),hi=angle(intervals[k][1]);
        const Point normal{std::cos(.5*(lo+hi)),0.,std::sin(.5*(lo+hi))};
        near(roof.knots[1][start+2],intervals[k][0]);
        near(roof.knots[1][start+3],intervals[k][1]);
        for(Index a=0;a<9;++a) {
            const auto b=6*Arch::stations+3*start+a;
            check(p.control[a]==roof.control[b]&&p.weights[a]==roof.weights[b],"Gap in branch mouth");
            for(Index d=0;d<4;++d) {
                const auto row=rows[4*a+d];
                check(row==parent[4*b+d],"Disconnected velocity or pressure trace");
                check(bool(fixed.count(row))==(a!=4&&d!=3),"Wrong mouth rim conditions");
            }
            for(Index d=0;d<3;++d) {
                const auto row=rows[4*27+3*a+d];
                check(row==parent[4*9*Arch::stations+3*b+d]&&fixed.count(row),"Disconnected ALE trace");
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
            check(j>=4*18&&j<4*27&&j%4!=3,"Nonterminal velocity slot");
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

int main() { verify(); }
