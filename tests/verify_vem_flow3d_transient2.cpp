#include "eonsim/vem_flow3d_transient2.hpp"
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

Problem warped() {
    Problem p;
    p.mesh=box(2,2,2);
    for(auto& x:p.mesh.vertices) if(x==Point{.5,.5,.5}) x={.57,.45,.54};
    p.dt=.08;
    p.steps=2;
    p.density=.5;
    p.viscosity=.2;
    p.linear_tolerance=1e-11;
    return p;
}

Point errors(const QuadraticResult& r,const Problem& p,double speed,bool uniform,double amplitude) {
    Point err{};
    const double t=p.steps*p.dt;
    for(std::size_t i=0;i<r.local.size();++i) {
        const auto& cell=r.local[i];
        const auto& q=r.projections[i];
        for(std::size_t j=0;j<cell.positions.size();++j) {
            const auto x=cell.positions[j],exact=p.boundary(x,t),u=q.velocity_at(x);
            for(int d=0;d<3;++d)
                err[0]=std::max({err[0],std::abs(u[d]-exact[d]),std::abs(cell.velocity[j][d]-exact[d])});
            const double pressure=uniform?0.:amplitude*(x[0]-speed*t-.5-2*(x[1]-.5)+.3*(x[2]-.5));
            err[1]=std::max(err[1],std::abs(q.pressure_at(x)-pressure));
            err[2]=std::max(err[2],std::abs(q.divergence_at(x)));
        }
    }
    MPI_Allreduce(MPI_IN_PLACE,err.data(),3,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
    return err;
}

void verify(int rank,const Problem& p,double speed,bool uniform) {
    const auto r=solve_quadratic_transient(MPI_COMM_WORLD,p);
    check(int(r.history.size())==p.steps&&r.local.size()==r.projections.size(),"Missing P2 ALE state");
    for(int i=0;i<p.steps;++i) {
        const auto& s=r.history[i];
        const double t=(i+1)*p.dt,volume=uniform?1+.3*t:1.;
        check(std::abs(s.time-t)<1e-13&&std::abs(s.volume-volume)<1e-11&&
              s.gcl<1e-11&&s.residual<=p.tolerance&&s.divergence_l2<=p.tolerance&&
              std::abs(s.grid_power_defect)<1e-10&&std::abs(s.energy_residual)<1e-8,
              "P2 transient geometry, momentum, continuity or energy");
        if(uniform) {
            const double kinetic=.5*p.density*(1.+4.+16.)/64;
            check(std::abs(s.kinetic_energy-kinetic*volume)<1e-9&&
                  std::abs(s.mesh_boundary_power-.3*kinetic)<1e-9&&
                  std::abs(s.mass_change_power-.3*kinetic)<1e-9&&
                  std::abs(s.mesh_power)<1e-9,"Free-stream ALE work");
        } else {
            // On the unit cube, integral |u|^2 = 3a^2/5 and the advection
            // work before subtracting the mesh velocity is rho*a^3/2.
            const double a=1+t,k=.5*p.density*a*a;
            check(s.iterations>0&&s.krylov_iterations>0&&
                  std::abs(s.kinetic_energy-.6*k)<1e-8&&
                  std::abs(s.be_dissipation-.3*p.density*p.dt)<1e-8&&
                  std::abs(s.viscous_dissipation-4*p.viscosity*a*a)<1e-8&&
                  std::abs(s.mesh_power+speed*k)<1e-8&&
                  std::abs(s.convective_power-(a-speed)*k)<1e-8,"P2 transient integrated powers");
        }
    }
    const auto err=errors(r,p,speed,uniform,1+p.steps*p.dt);
    if(!rank) std::cout<<"Transient2 uniform="<<uniform<<" speed="<<speed<<" velocity="<<err[0]
                       <<" pressure="<<err[1]<<" divergence="<<err[2]<<std::endl;
    check(err[0]<1e-8&&err[1]<1e-8&&err[2]<1e-8,"P2 ALE trace, projection or pressure mismatch");
}

Problem manufactured(double speed,bool nonlinear_time=false) {
    auto p=warped();
    if(speed!=0) p.motion=[speed](Point x,double t){x[0]+=speed*t;return x;};
    // At fixed reference X=x-speed*t, use a time-linear manufactured
    // velocity for exact reproduction, then a quadratic for refinement.
    p.initial=p.boundary=[speed,nonlinear_time](Point x,double t)->Point {
        const double a=1+(nonlinear_time?t*t:t),X=x[0]-speed*t;
        return {a*x[1]*x[1],a*x[2]*x[2],a*X*X};
    };
    p.force=[speed,nonlinear_time,rho=p.density,mu=p.viscosity](Point x,double t)->Point {
        const double a=1+(nonlinear_time?t*t:t),X=x[0]-speed*t,y=x[1],z=x[2];
        const double rate=nonlinear_time?2*t:1;
        return {rho*(rate*y*y+2*a*a*y*z*z)+a*(1-2*mu),
                rho*(rate*z*z+2*a*a*z*X*X)+a*(-2-2*mu),
                rho*(rate*X*X+2*a*X*(a*y*y-speed))+a*(.3-2*mu)};
    };
    return p;
}

void refine(int rank) {
    constexpr double speed=.4,end=.16;
    auto p=manufactured(speed,true);
    Point prev{};
    for(int steps:{2,4,8,16}) {
        p.steps=steps;
        p.dt=end/steps;
        const auto r=solve_quadratic_transient(MPI_COMM_WORLD,p);
        const auto e=errors(r,p,speed,false,1+end*end);
        if(!rank) std::cout<<"P2 ALE dt="<<p.dt<<" trace_error="<<e[0]<<" pressure_error="<<e[1]<<std::endl;
        if(steps>2) for(int field=0;field<2;++field)
            check(prev[field]>1.8*e[field]&&prev[field]<2.2*e[field],"Expected first-order BE convergence");
        prev=e;
    }
}

void reject(const Problem& p,const char* message) {
    bool rejected=false;
    try { solve_quadratic_transient(MPI_COMM_WORLD,p); }
    catch(const std::runtime_error&) { rejected=true; }
    check(rejected,message);
}
} // namespace

int main(int argc,char** argv) {
    MPI_Init(&argc,&argv);
    int rank=0,status=0;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    try {
        auto p=warped();
        p.initial=p.boundary=[](Point,double)->Point{return {.125,-.25,.5};};
        p.motion=[](Point x,double t) {
            if(x[0]==.57) x[1]+=.2*t;
            x[2]*=1+.3*t;
            return x;
        };
        verify(rank,p,0,true);
        verify(rank,manufactured(0),0,false);
        verify(rank,manufactured(.4),.4,false);
        refine(rank);
        p=warped();
        p.initial=[](Point x,double)->Point{return {x[0],0,0};};
        reject(p,"Incompatible initial P2 flux accepted");
        p=warped();
        p.boundary=[](Point x,double t)->Point{return {t*x[0],0,0};};
        reject(p,"Incompatible transient boundary flux accepted");
        p.boundary={};
        p.steps=1;
        // Both endpoint Jacobians are positive, the midpoint collapses.
        p.motion=[dt=p.dt](Point x,double t){x[0]*=1-2*t/dt;x[1]*=1-2*t/dt;return x;};
        reject(p,"In-step P2 ALE collapse accepted");
    } catch(const std::exception& e) {
        if(!rank) std::cerr<<e.what()<<'\n';
        status=1;
    }
    MPI_Finalize();
    return status;
}
