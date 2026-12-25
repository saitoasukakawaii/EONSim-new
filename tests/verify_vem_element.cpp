#include "eonsim/vem.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
using namespace eonsim;
using Polygon=std::vector<VemPoint>;
using Vector=std::vector<double>;
double worst_error=0;

void near(double actual,double expected,const char* what) {
    const double error=std::abs(actual-expected)/std::max(1.0,std::abs(expected));
    if(!std::isfinite(error)||error>4e-12)throw std::runtime_error(what);
    worst_error=std::max(worst_error,error);
}

template<class Work> void rejects(Work work) {
    try {work();} catch(const std::runtime_error&) {return;}
    throw std::runtime_error("Invalid input accepted");
}

void null_mode(const Vector& k,const Vector& u) {
    for(std::size_t i=0;i<u.size();++i) {
        double r=0;
        for(std::size_t j=0;j<u.size();++j)r+=k.at(i*u.size()+j)*u[j];
        near(r,0,"Null mode has nonzero internal force");
    }
}

// Check all entries against a direct Gram product and engineering-strain
// B^T C B. This also tests non-affine modes on non-orthogonal projections.
void check_cell(const Polygon& x,double area) {
    const auto n=x.size();
    const auto g=vem_projection(x);
    near(g.area,area,"Area");
    const auto k=vem_poisson(g,2);
    null_mode(k,Vector(n,1));
    for(std::size_t i=0;i<n;++i) {
        double p=0;
        for(std::size_t j=0;j<n;++j)p+=g.projector(i,j)*(2+3*x[j][0]-x[j][1]);
        near(p,2+3*x[i][0]-x[i][1],"Affine reproduction");
    }
    for(bool stress:{false,true}) {
        // E=10, nu=1/4 give mu=4 and lambda=4 (strain) or 8/3 (stress).
        const auto elastic=vem_elasticity(g,10,0.25,stress);
        const double lambda=stress?8.0/3:4;
        Vector tx(2*n),ty(2*n),rotation(2*n);
        for(std::size_t i=0;i<n;++i) {
            tx[2*i]=ty[2*i+1]=1;
            rotation[2*i]=-x[i][1];
            rotation[2*i+1]=x[i][0];
        }
        null_mode(elastic,tx);
        null_mode(elastic,ty);
        null_mode(elastic,rotation);
        for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<n;++j) {
            double s=0,pp=0;
            for(std::size_t l=0;l<n;++l) {
                s+=((i==l)-g.projector(l,i))*((j==l)-g.projector(l,j));
                pp+=g.projector(i,l)*g.projector(l,j);
            }
            near(pp,g.projector(i,j),"Projection idempotence");
            const auto a=g.gradient[i],b=g.gradient[j];
            near(k[i*n+j],2*(area*(a[0]*b[0]+a[1]*b[1])+s),"Poisson stiffness");
            const double bi[2][3]={{a[0],0,a[1]},{0,a[1],a[0]}};
            const double bj[2][3]={{b[0],0,b[1]},{0,b[1],b[0]}};
            for(int r=0;r<2;++r)for(int c=0;c<2;++c) {
                const auto u=bi[r],v=bj[c];
                const double value=(lambda+8)*(u[0]*v[0]+u[1]*v[1])
                                   +lambda*(u[0]*v[1]+u[1]*v[0])+4*u[2]*v[2];
                near(elastic[(2*i+r)*2*n+2*j+c],area*value+(r==c?8*s:0),"Elastic stiffness");
            }
        }
    }
}

void p1_and_scaling() {
    // Unit right triangle, k=2, exact P1 basis gradients (-1,-1),(1,0),(0,1).
    const Vector expected{2,-1,-1,-1,1,0,-1,0,1};
    for(double h:{1e-140,1.0,1e140}) {
        const auto g=vem_projection({{0,0},{h,0},{0,h}});
        const auto k=vem_poisson(g,2);
        for(std::size_t i=0;i<expected.size();++i)near(k.at(i),expected[i],"P1 equivalence");
    }
    const double t=1e12;
    const auto g=vem_projection({{t,t},{t,t+1},{t+1,t+1},{t+1,t}});
    near(g.area,1,"Translated area");
    const auto k=vem_poisson(g,3);
    const Vector checkerboard{1,-1,1,-1};
    for(std::size_t i=0;i<4;++i) {
        double r=0;
        for(std::size_t j=0;j<4;++j)r+=k[4*i+j]*checkerboard[j];
        near(r,3*checkerboard[i],"Checkerboard stabilization");
    }
}

void projected_stress() {
    const std::array<VemPoint,2> gradient{{{1,3},{-1,2}}};
    for(bool plane_stress:{false,true}) {
        const auto stress=vem_stress(gradient,10,0.25,plane_stress);
        near(stress[0],plane_stress?16:20,"Projected stress xx");
        near(stress[1],plane_stress?24:28,"Projected stress yy");
        near(stress[2],8,"Projected shear stress");
    }
}

void invalid_input() {
    const double nan=std::numeric_limits<double>::quiet_NaN();
    const double inf=std::numeric_limits<double>::infinity();
    for(const Polygon& x:std::vector<Polygon>{
        {{0,0},{1,0}},{{0,0},{1,0},{2,0}},{{0,0},{1,0},{1,0},{0,1}},
        {{0,0},{1,0},{0,1},{0,0}},{{0,0},{1,0},{0,nan}},{{0,0},{inf,0},{0,1}},
        {{0,0},{1,1},{0,1},{1,0}},{{0,3},{2,-3},{-3,1},{3,1},{-2,-3}},
        {{0,0},{3,0},{3,3},{2,3},{2,1},{1,1},{1,3},{0,3}}
    })rejects([&]{vem_projection(x);});
    const auto g=vem_projection({{0,0},{1,0},{0,1}});
    for(double k:{nan,inf,0.0,-1.0}) {
        rejects([&]{vem_poisson(g,k);});
        rejects([&]{vem_elasticity(g,k,0.2,false);});
    }
    for(double nu:{nan,inf,-1.0,0.5})rejects([&]{vem_elasticity(g,1,nu,true);});
    rejects([]{vem_poisson({},1);});
    rejects([&]{vem_stress({{{0,nan},{1,0}}},1,0.2,true);});
    rejects([]{vem_stress({{{1,0},{0,1}}},1e308,0.49,false);});
    rejects([]{vem_stress({{{100,0},{0,1}}},1e307,0.1,false);});
}

} // namespace

int main() {
    try {
        check_cell({{0,0},{1,0},{0,1}},0.5);
        check_cell({{0,0},{1,0},{2,0},{2,1},{0,1}},2);
        // The vertex mean lies outside this L; an interior kernel still exists.
        Polygon l{{0,0},{4,0},{4,1},{1,1},{1,4},{0,4}};
        check_cell(l,7);
        std::reverse(l.begin(),l.end());
        check_cell(l,7);
        p1_and_scaling();
        projected_stress();
        invalid_input();
        std::cout<<"VEM element checks passed, max scaled error "<<worst_error<<'\n';
        return 0;
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
