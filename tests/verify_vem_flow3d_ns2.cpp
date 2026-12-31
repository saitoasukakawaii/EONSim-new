#include "eonsim/vem_flow3d_stokes2.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
using namespace eonsim::flow3d;

void check(bool ok,const char* reason) {
    int failed=!ok;
    MPI_Allreduce(MPI_IN_PLACE,&failed,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    if(failed) throw std::runtime_error(reason);
}

void reject(const Problem& p,const char* reason) {
    bool failed=false;
    try { solve_quadratic_navier_stokes(MPI_COMM_WORLD,p); }
    catch(const std::runtime_error&) { failed=true; }
    check(failed,reason);
}

Problem patch() {
    Problem p;
    p.mesh=box(2,2,2);
    for(auto& x:p.mesh.vertices) if(x==Point{.5,.5,.5}) x={.57,.45,.54};
    p.density=.5;
    p.viscosity=.2;
    p.tolerance=1e-10;
    p.boundary=[](Point a,double)->Point {
        const auto [x,y,z]=a;
        return {x*x,-2*x*y+z*z,y*y};
    };
    // f = grad p - mu Delta u + rho (u.grad) u. The last component of
    // convection includes both the xy^2 and yz^2 monomials.
    p.force=[rho=p.density](Point a,double)->Point {
        const auto [x,y,z]=a;
        return {.8+rho*2*x*x*x,-1.1+rho*(2*x*x*y-2*x*z*z+2*y*y*z),
                1.9+rho*(-4*x*y*y+2*y*z*z)};
    };
    return p;
}

void convergence(const Problem& p,const QuadraticResult& r) {
    check(r.history.size()==1&&r.local.size()==r.projections.size(),"Missing steady P2 state");
    const auto& s=r.history.front();
    check(s.iterations>0&&s.iterations<=p.max_iterations&&s.krylov_iterations>0&&
          s.jacobian_actions>=s.krylov_iterations&&s.residual<=p.tolerance&&
          s.divergence_l2<=p.tolerance&&std::abs(s.volume-1)<1e-12,
          "Quadratic NS convergence or continuity");
    double mean=0,error=0;
    for(std::size_t i=0;i<r.local.size();++i) {
        const auto& a=r.local[i];
        const auto& q=r.projections[i];
        mean+=a.volume*a.pressure;
        // A zero average does not guarantee zero linear divergence. Sample
        // the entire P1 virtual divergence at all original and enriched nodes.
        for(const auto& x:a.positions) error=std::max(error,std::abs(q.divergence_at(x)));
    }
    MPI_Allreduce(MPI_IN_PLACE,&mean,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    check(std::abs(mean)<1e-11&&error<1e-9,"Pressure gauge or linear divergence");
    check(std::abs(s.energy_residual)<1e-8&&std::abs(s.pressure_power)<1e-9&&
          std::abs(s.viscous_dissipation+s.convective_power-s.body_power-s.prescribed_power)<1e-8,
          "Quadratic NS power balance");
}

void manufactured(int rank) {
    auto p=patch();
    const auto r=solve_quadratic_navier_stokes(MPI_COMM_WORLD,p);
    convergence(p,r);
    const auto& s=r.history.front();
    double error[2]{};
    for(std::size_t i=0;i<r.local.size();++i) {
        const auto& a=r.local[i];
        const auto& q=r.projections[i];
        for(std::size_t j=0;j<a.positions.size();++j) {
            const auto x=a.positions[j],exact=p.boundary(x,0),v=q.velocity_at(x);
            for(int d=0;d<3;++d)
                error[0]=std::max({error[0],std::abs(v[d]-exact[d]),std::abs(a.velocity[j][d]-exact[d])});
            const double pressure=1.2*(x[0]-.5)-.7*(x[1]-.5)+2.3*(x[2]-.5);
            error[1]=std::max(error[1],std::abs(q.pressure_at(x)-pressure));
        }
    }
    MPI_Allreduce(MPI_IN_PLACE,error,2,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
    if(!rank) std::cout<<"NS2 warped newton="<<s.iterations<<" krylov="<<s.krylov_iterations
        <<" velocity="<<error[0]<<" pressure="<<error[1]<<" residual="<<s.residual
        <<" div_L2="<<s.divergence_l2<<" convection="<<s.convective_power
        <<" power_residual="<<s.energy_residual<<'\n';
    check(error[0]<1e-8&&error[1]<1e-8,"Quadratic NS trace, projection or P1 pressure recovery");
    // Exact integrals on the unit cube. The nonzero fifth-degree work tests
    // both the convective volume integral and the cubic load quadrature.
    const double advective=-11*p.density/60;
    check(std::abs(s.convective_power-advective)<1e-8&&
          std::abs(s.body_power-(13./12+advective))<1e-8&&
          std::abs(s.prescribed_power-.25)<1e-8&&
          std::abs(s.viscous_dissipation-4./3)<1e-8&&
          std::abs(s.kinetic_energy-p.density*16/45)<1e-8,"Quadratic NS integrated power");
    p.max_iterations=1;
    reject(p,"Unconverged quadratic NS step accepted");
}

void driven(int rank) {
    auto p=patch();
    p.boundary={};
    p.force=[](Point a,double)->Point {
        const auto [x,y,z]=a;
        return {y+z*z,z-x*x,x+.1*x*y};
    };
    const auto a=solve_quadratic_navier_stokes(MPI_COMM_WORLD,p);
    convergence(p,a);
    p.density*=3;
    const auto b=solve_quadratic_navier_stokes(MPI_COMM_WORLD,p);
    convergence(p,b);
    double change=0;
    for(std::size_t i=0;i<a.local.size();++i) {
        const auto& u=a.local[i].velocity;
        const auto& v=b.local[i].velocity;
        for(std::size_t j=0;j<u.size();++j) for(int d=0;d<3;++d)
            change=std::max(change,std::abs(u[j][d]-v[j][d]));
    }
    MPI_Allreduce(MPI_IN_PLACE,&change,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
    const auto& s=b.history.front();
    if(!rank) std::cout<<"NS2 body work="<<s.body_power<<" density_response="<<change
                       <<" div_L2="<<s.divergence_l2<<" power_residual="<<s.energy_residual<<'\n';
    check(s.kinetic_energy>1e-10&&s.body_power>1e-8&&std::abs(s.prescribed_power)<1e-12&&
          change>1e-9,"Forced no-slip flow did not respond to fluid inertia");
}

void invalid() {
    auto p=patch();
    p.dt=.1;
    reject(p,"Transient configuration accepted by steady NS");
    p.dt=0;
    p.boundary=[](Point x,double){return x;};
    reject(p,"Incompatible prescribed flux");
    p.boundary={};
    p.force=[](Point x,double)->Point {
        return {0,0,x[0]>.7?std::numeric_limits<double>::quiet_NaN():1.};
    };
    reject(p,"Nonfinite body force");
    p.force={};
    p.viscosity=0;
    reject(p,"Invalid viscosity");
}
} // namespace

int main(int argc,char** argv) {
    MPI_Init(&argc,&argv);
    int rank,status=0;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    try { manufactured(rank); driven(rank); invalid(); }
    catch(const std::exception& e) {
        if(!rank) std::cerr<<e.what()<<'\n';
        status=1;
    }
    MPI_Finalize();
    return status;
}
