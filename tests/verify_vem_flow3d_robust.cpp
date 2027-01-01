#include "eonsim/vem_flow3d.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace eonsim::flow3d;

void check(bool ok,const char* reason) {
    int failed=!ok;
    MPI_Allreduce(MPI_IN_PLACE,&failed,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    if(failed) throw std::runtime_error(reason);
}

double velocity_error(const Result& r,bool shear=false) {
    double error=0;
    for(const auto& c:r.local) for(std::size_t i=0;i<c.velocity.size();++i) {
        const auto v=c.velocity[i];
        error=std::max(error,std::hypot(v[0]-(shear?c.positions[i][1]:0.),v[1],v[2]));
    }
    MPI_Allreduce(MPI_IN_PLACE,&error,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
    return error;
}

// Exact P0 averages on nonuniform boxes. The potential x^3 + 2xy - z^2
// has mean 5/12 on the unit cube. Shear adds rho*y^2/2 to the pressure.
double pressure_error(const Result& r,double amplitude,double shear_density=0) {
    double error=0;
    for(const auto& c:r.local) {
        const auto [x,y,z]=c.center;
        Point h{};
        for(auto a:c.positions) for(int j=0;j<3;++j)
            h[j]=std::max(h[j],2*std::abs(a[j]-c.center[j]));
        const double phi=x*x*x+x*h[0]*h[0]/4+2*x*y-z*z-h[2]*h[2]/12-5./12;
        const double bernoulli=.5*shear_density*(y*y+h[1]*h[1]/12-1./3);
        error=std::max(error,std::abs(c.pressure-amplitude*phi-bernoulli));
    }
    MPI_Allreduce(MPI_IN_PLACE,&error,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
    return error;
}

void gradient(int rank) {
    Problem p;
    p.mesh=box(2,2,2);
    for(auto& x:p.mesh.vertices) for(int d=0;d<3;++d)
        if(x[d]==.5) x[d]=Point{.37,.58,.46}[d];
    p.convection=false;
    p.viscosity=.05;
    p.force=[](Point x,double)->Point{return {3*x[0]*x[0]+2*x[1],2*x[0],-2*x[2]};};
    const double baseline=velocity_error(solve(MPI_COMM_WORLD,p));
    p.pressure_robust=true;
    const auto still=solve(MPI_COMM_WORLD,p);
    const double speed=velocity_error(still),pressure=pressure_error(still,1);
    check(baseline>1e-5 && speed<1e-9 && pressure<1e-9,"Gradient force contaminated Stokes");

    // curl(u) x u = -grad(y^2/2). Using the ordinary pressure here would
    // allow an omitted rotational term to silently pass the velocity test.
    p.convection=p.rotational=true;
    p.density=1.5;
    p.viscosity=.4;
    p.tolerance=1e-10;
    p.boundary=[](Point x,double)->Point{return {x[1],0,0};};
    const auto unscaled=p.force;
    p.force={};
    const auto ref=solve(MPI_COMM_WORLD,p);
    p.force=[&](Point x,double t) {
        auto v=unscaled(x,t);
        for(auto& a:v) a*=100;
        return v;
    };
    const auto loaded=solve(MPI_COMM_WORLD,p);
    const double shear=std::max(velocity_error(ref,true),velocity_error(loaded,true));
    const double bernoulli=std::max(pressure_error(ref,0,p.density),pressure_error(loaded,100,p.density));
    const auto& s=loaded.history.back();
    check(shear<1e-8 && bernoulli<1e-8 && std::abs(s.kinetic_energy-p.density/6)<1e-8 &&
          std::abs(s.convective_power)<1e-12,"Rotational pressure shift or kinetic energy");
    if(!rank) std::cout<<"Stokes centroid_speed="<<baseline<<" reconstructed_speed="<<speed
                       <<" pressure_error="<<pressure<<" shear_error="<<shear
                       <<" Bernoulli_error="<<bernoulli<<'\n';
}

// A genuinely convective field: (u.grad)u=(2*y*z^2,0,0), p=x-1/2.
// The pressure variable is P0 Bernoulli pressure with zero global mean.
// Integrate the squared errors of the computed fields, including the
// pressure variance within each cell, against the analytic solution.
void convergence(int rank) {
    double previous_u=0,previous_p=0;
    for(int n:{2,3,4}) {
        Problem p;
        p.mesh=box(n,n,n);
        p.viscosity=.2;
        p.tolerance=1e-8;
        p.linear_tolerance=1e-10;
        p.rotational=p.pressure_robust=true;
        p.boundary=[](Point x,double)->Point{return {x[1]*x[1],x[2]*x[2],0};};
        p.force=[](Point x,double)->Point{return {2*x[1]*x[2]*x[2]+.6,-.4,0};};
        const auto result=solve(MPI_COMM_WORLD,p);
        const double h=1./n,h2=h*h;
        const auto moment=[h](double a,int k) {
            return (std::pow(a+h/2,k+1)-std::pow(a-h/2,k+1))/(h*(k+1));
        };
        double err[2]{};
        for(const auto& c:result.local) {
            const auto [x,y,z]=c.center;
            double du=2*h2*h2/180;
            for(int i=0;i<3;++i) {
                const double a=i==0?y:z;
                const double b=c.mean_velocity[i]-(i<2?a*a+h2/12:0.);
                du+=b*b;
                for(int j=0;j<3;++j)
                    du+=h2/12*std::pow(c.velocity_slope[i][j]-(j==i+1?2*a:0.),2);
            }
            const double y4=moment(y,4),z4=moment(z,4);
            const double dp=c.pressure-(x-.5+.5*(y4+z4)-.2);
            const double variance=h2/12+.25*(moment(y,8)-y4*y4+moment(z,8)-z4*z4);
            err[0]+=c.volume*du;
            err[1]+=c.volume*(dp*dp+variance);
        }
        MPI_Allreduce(MPI_IN_PLACE,err,2,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
        const double u=std::sqrt(err[0]),q=std::sqrt(err[1]);
        if(!rank) std::cout<<"rotation n="<<n<<" projected_velocity_L2="<<u
                           <<" Bernoulli_L2="<<q<<'\n';
        check(u<.05 && q<.3 && result.history.back().divergence_l2<1e-8,
              "Rotational manufactured solution error");
        if(n>2) {
            const double ratio=double(n)/(n-1);
            check(previous_u/u>std::pow(ratio,1.7) && previous_p/q>std::pow(ratio,.8),
                  "Insufficient rotational convergence");
        }
        previous_u=u;
        previous_p=q;
    }
}

void moving() {
    Problem p;
    p.mesh=box(2,2,2);
    p.dt=.05;
    p.steps=2;
    p.pressure_robust=true;
    p.motion=[](Point x,double t) {
        if(x==Point{.5,.5,.5}) x[0]+=.6*t;
        return x;
    };
    p.force=[](Point x,double t)->Point{return {(1+t)*x[1],(1+t)*x[0],3*x[2]*x[2]};};
    p.rotational=true;
    p.pressure_robust=false;
    bool rejected=false;
    try { solve(MPI_COMM_WORLD,p); } catch(const std::runtime_error&) { rejected=true; }
    check(rejected,"Unreconstructed rotational transport was not rejected");
    p.pressure_robust=true;
    const auto rotation=solve(MPI_COMM_WORLD,p);
    check(velocity_error(rotation)<1e-9 && rotation.history.back().gcl<1e-12,
          "Rotational ALE gradient force");
    p.rotational=false;
    p.energy_balanced_ale=true;
    rejected=false;
    try { solve(MPI_COMM_WORLD,p); } catch(const std::runtime_error&) { rejected=true; }
    check(rejected,"Balanced ALE without rotational transport was not rejected");
    p.energy_balanced_ale=false;
    const auto ale=solve(MPI_COMM_WORLD,p);
    check(velocity_error(ale)<1e-9 && ale.history.back().gcl<1e-12,"ALE gradient force");

    // The physical pressure z^3 - 1 vanishes on the free membrane. Its
    // nonzero mean is fixed by the interface, so a gauge shift is visible.
    p.motion={};
    p.wall=membrane(1,3);
    p.force=[](Point x,double)->Point{return {0,0,3*x[2]*x[2]};};
    const auto fsi=solve(MPI_COMM_WORLD,p);
    double error=velocity_error(fsi);
    for(const auto& c:fsi.local) {
        const double z=c.center[2];
        error=std::max(error,std::abs(c.pressure-(z*z*z+z/16-1)));
    }
    for(const auto& step:fsi.history) {
        for(double v:step.wall_velocity) error=std::max(error,std::abs(v));
        for(double f:step.fluid_on_wall) error=std::max(error,std::abs(f));
    }
    check(error<1e-9,"Hydrostatic membrane equilibrium");
}

void decay(int rank) {
    Problem p;
    p.mesh=box(2,2,2);
    p.pressure_robust=p.rotational=true;
    p.dt=.025;
    p.steps=4;
    p.viscosity=.08;
    // Curl of a scalar stream function times e_z. On this symmetric mesh
    // opposing x and y face fluxes cancel exactly, including at t=0.
    p.initial=[](Point a,double)->Point {
        const auto [x,y,z]=a;
        const double X=x*(1-x),Y=y*(1-y),w=256*X*Y*z*(1-z);
        return {w*X*(1-2*y),-w*Y*(1-2*x),0};
    };
    const auto r=solve(MPI_COMM_WORLD,p);
    double power=0,balance=0;
    for(std::size_t i=0;i<r.history.size();++i) {
        const auto& s=r.history[i];
        power=std::max(power,std::abs(s.convective_power));
        if(i) {
            const double loss=(r.history[i-1].kinetic_energy-s.kinetic_energy)/p.dt;
            balance=std::max(balance,std::abs(loss-s.viscous_dissipation-s.be_dissipation));
            check(balance<1e-9 && s.viscous_dissipation>0 && s.be_dissipation>0,
                  "Fixed-domain backward Euler energy balance");
        }
        check(s.kinetic_energy>1e-9 && (!i || s.kinetic_energy<r.history[i-1].kinetic_energy)
              && power<1e-12 && s.divergence_l2<=p.tolerance,"Unforced rotation energy decay");
    }
    if(!rank) std::cout<<"energy_first="<<r.history.front().kinetic_energy
                       <<" energy_last="<<r.history.back().kinetic_energy<<" max_power="<<power<<" balance="<<balance<<'\n';
}
} // namespace

int main(int argc,char** argv) {
    MPI_Init(&argc,&argv);
    int rank,status=0;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    try { gradient(rank); convergence(rank); moving(); decay(rank); }
    catch(const std::exception& e) {
        if(!rank) std::cerr<<e.what()<<'\n';
        status=1;
    }
    MPI_Finalize();
    return status;
}
