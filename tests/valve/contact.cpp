#include "eonsim/valve/contact.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace eonsim::valve;

void require(bool ok,const char* what) {
    if (!ok) throw std::runtime_error(what);
}
void near(double got, double target, double tol, const char* what) {
    require(std::abs(got-target)<=tol,what);
}

constexpr double h=0.1, k=40.;
const Faces pair_faces{{0,1,2},{3,4,5}};
const std::vector<int> pair_ids{0,1};

void parallel_contact(int n) {
    Faces f;
    std::vector<int> id;
    Points x;
    for (int i=0;i<n;++i) {
        x.insert(x.end(),{{0,0,0},{1,0,0},{0,1,0}});
        f.push_back({3*i,3*i+1,3*i+2});
        id.push_back(i);
    }
    for (double z : {0.14,0.1,0.0999999,0.08,0.065,0.08,0.1,0.12}) {
        for (size_t i=0;i<x.size();++i) x[i][2]=z*(i/3);
        Points gradient(x.size(),Vec{1,2,3});
        double curvature=0;
        auto add=[&](int i,int j,double v) {
            if (i%3==2 && j%3==2) curvature+=(i/9)*(j/9)*v;
        };
        const auto c=contact(x,f,id,h,k,gradient,add);
        const double p=std::max(0.,h-z);
        require(c.active==(z<h ? n-1 : 0),"parallel active count");
        near(c.penetration,p,1e-14,"parallel penetration");
        near(c.energy,0.5*k*p*p*(n-1),1e-14,"parallel energy");
        near(curvature,z<h ? k*(n-1) : 0.,1e-11,"parallel tangent");
        for (int i=0;i<3*n;++i) {
            const double s=(i/3==0)-(i/3==n-1);
            near(gradient[i][2]-3.,s*k*p/3.,1e-13,"parallel normal force");
            near(gradient[i][0],1.,1e-14,"spurious tangential force");
            near(gradient[i][1],2.,1e-14,"spurious tangential force");
        }
    }
}

// Differentiate the energy and residual away from nearest-feature switches.
// Each test also checks force and moment balance at the current geometry.
double check_tangent(const Points& x, double distance) {
    Points g(6);
    double H[18][18]{};
    auto add=[&](int i,int j,double v){ H[i][j]+=v; };
    const auto result=contact(x,pair_faces,pair_ids,h,k,g,add);
    require(result.active==1,"missing contact");
    near(result.penetration,h-distance,1e-13,"wrong separating feature");
    for (int a=0;a<3;++a) {
        const int b=(a+1)%3,c=(a+2)%3;
        double force=0,moment=0;
        for (int i=0;i<6;++i) {
            force+=g[i][a];
            moment+=x[i][b]*g[i][c]-x[i][c]*g[i][b];
        }
        near(force,0,1e-13,"unbalanced force");
        near(moment,0,1e-13,"unbalanced moment");
    }
    const double eps=1.e-6;
    double max_error=0;
    for (int j=0;j<18;++j) {
        Points xp=x,xm=x,gp(6),gm(6);
        xp[j/3][j%3]+=eps;
        xm[j/3][j%3]-=eps;
        const auto cp=contact(xp,pair_faces,pair_ids,h,k,gp);
        const auto cm=contact(xm,pair_faces,pair_ids,h,k,gm);
        near((cp.energy-cm.energy)/(2*eps),g[j/3][j%3],1e-8,"energy gradient");
        for (int i=0;i<18;++i) {
            near(H[i][j],H[j][i],1e-11,"tangent symmetry");
            const double fd=(gp[i/3][i%3]-gm[i/3][i%3])/(2*eps);
            max_error=std::max(max_error,std::abs(H[i][j]-fd));
            near(H[i][j],fd,1e-7,"contact Hessian");
        }
    }
    return max_error;
}

void crossing_and_filtering() {
    Points x{{0,0,0},{1,0,0},{0,1,0},{0,0,.2},{1,0,.2},{0,1,.2}},g(6);
    Points dx(6,Vec{.2,.3,.4});
    near(contact_step_limit(x,dx,pair_faces,pair_ids),1,0,"common translation");
    for (int i=3;i<6;++i) dx[i][2]-=.5;
    const auto alpha=contact_step_limit(x,dx,pair_faces,pair_ids);
    near(alpha,.32,1e-14,"through-step not limited");
    for (int i=0;i<6;++i) for (int a=0;a<3;++a) x[i][a]+=alpha*dx[i][a];
    const auto result=contact(x,pair_faces,pair_ids,h,k,g);
    near(result.penetration,.06,1e-14,"limited trial");
    require(!contact(x,pair_faces,{4,4},h,k,g).active,"same leaflet");
    require(!contact(x,{{0,1,2},{0,4,5}},pair_ids,h,k,g).active,"sewn faces");
    bool caught=false;
    try {
        x={{0,0,0},{2,0,0},{0,2,0},{.2,.2,-.5},{.2,.2,.5},{.5,.5,.5}};
        contact(x,pair_faces,pair_ids,h,k,g);
    } catch (const std::domain_error&) { caught=true; }
    require(caught,"undetected piercing");
    caught=false;
    try {
        x[3]=x[0];
        contact(x,pair_faces,pair_ids,h,k,g);
    } catch (const std::domain_error&) { caught=true; }
    require(caught,"zero-distance normal");
}
} // namespace

int main() {
    try {
        parallel_contact(2);
        parallel_contact(3);
        crossing_and_filtering();
        const double error=std::max({
            check_tangent({{0,0,0},{1,0,0},{0,1,0},{.2,.3,.06},{.3,.4,.5},{.4,.1,.6}},.06),
            check_tangent({{-1,0,0},{1,0,0},{0,1,-1},{0,-1,.07},{.3,1,.07},{0,0,1}},.07),
            check_tangent({{0,0,0},{1,0,0},{0,1,0},{.3,-.03,.04},{.3,-1,.5},{.6,-1,.7}},.05),
            check_tangent({{0,0,0},{1,0,0},{0,1,0},{-.04,-.03,.05},{-.4,-1,.5},{-.6,-1,.7}},
                          std::sqrt(.005))
        });
        std::cout<<"Valve contact passed, 2/3 leaflets, max absolute tangent error "<<error<<'\n';
        return 0;
    } catch (const std::exception& e) {
        std::cerr<<"Valve contact failed: "<<e.what()<<'\n';
        return 1;
    }
}
