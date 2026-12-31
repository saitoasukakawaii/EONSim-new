#include "eonsim/vem_flow3d.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace eonsim::flow3d;

void check(bool b,const char* reason) {
    int fail=!b;
    MPI_Allreduce(MPI_IN_PLACE,&fail,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    if(fail) throw std::runtime_error(reason);
}
void reject(const Problem& p,const char* why) {
    bool failed=false;
    try { solve(MPI_COMM_WORLD,p); } catch(const std::runtime_error&) { failed=true; }
    check(failed,why);
}
double maximum(double error) {
    MPI_Allreduce(MPI_IN_PLACE,&error,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
    return error;
}

void verify(int rank) {
    Problem p;
    p.mesh=box(2,2,2);
    p.initial=p.boundary=[](Point x,double) -> Point {return {x[1],0,0};};
    p.dt=.05;
    p.steps=3;
    p.viscosity=.15;
    // The Eulerian shear is stationary. The nodal ALE time derivative is
    // nonzero and must cancel the mesh part of the convective derivative.
    p.motion=[](Point x,double t) {x[1]*=1+.4*t;return x;};
    const auto moving=solve(MPI_COMM_WORLD,p);
    double error=0;
    for(const auto& s:moving.history) {
        error=std::max(error,std::abs(s.volume-1-.4*s.time));
        check(s.iterations>0 && s.gcl<1e-12,"ALE shear was not advanced");
    }
    for(const auto& c:moving.local) {
        error=std::max(error,std::abs(c.pressure));
        for(std::size_t i=0;i<c.velocity.size();++i) {
            const auto u=c.velocity[i];
            error=std::max(error,std::hypot(u[0]-c.positions[i][1],u[1],u[2]));
        }
    }
    const double shear=maximum(error);
    check(shear<1e-8,"ALE derivative cancellation failed");

    // Unsteady forced flow with non-affine velocity exercises the virtual
    // stiffness over multiple steps, including reuse on a fixed grid.
    p.motion=p.initial=p.boundary={};
    p.force=[](Point x,double t)->Point{return {x[1],t*x[2],-x[0]};};
    const auto fixed=solve(MPI_COMM_WORLD,p);
    p.motion=[](Point x,double){return x;};
    const auto identity=solve(MPI_COMM_WORLD,p);
    error=0;
    for(std::size_t j=0;j<fixed.local.size();++j) {
        const auto& a=fixed.local[j];
        const auto& b=identity.local.at(j);
        error=std::max(error,std::abs(a.pressure-b.pressure));
        for(std::size_t i=0;i<a.velocity.size();++i) for(int d=0;d<3;++d)
            error=std::max(error,std::abs(a.velocity[i][d]-b.velocity[i][d]));
    }
    const double stationary=maximum(error);
    check(stationary<1e-10 && fixed.history.back().iterations>0,"Fixed and identity ALE disagree");

    p={};
    p.mesh=box(3,3,2);
    p.viscosity=.1;
    p.steps=2;
    p.dt=.05;
    p.wall=membrane(1,3);
    p.wall_load=[](double t)->Vector{return {.9+t,-.25,.1,-.5};};
    const auto coupled=solve(MPI_COMM_WORLD,p);
    Vector v(4),d(4);
    double balance=0,amplitude=0;
    for(const auto& s:coupled.history) {
        for(int i=0;i<4;++i) {
            double r=-s.fluid_on_wall[i]-p.wall_load(s.time)[i];
            for(int j=0;j<4;++j)
                r+=p.wall->mass[i*4+j]*(s.wall_velocity[j]-v[j])/p.dt
                   +p.wall->stiffness[i*4+j]*s.wall_displacement[j];
            balance=std::max({balance,std::abs(r),
                              std::abs(s.wall_displacement[i]-d[i]-p.dt*s.wall_velocity[i])});
            amplitude=std::max(amplitude,std::abs(s.fluid_on_wall[i]));
        }
        v=s.wall_velocity;
        d=s.wall_displacement;
    }
    check(balance<1e-9 && amplitude>1e-3,"Dynamic membrane balance or reaction");
    p.density*=2;
    const auto heavier=solve(MPI_COMM_WORLD,p);
    double feedback=0;
    for(int i=0;i<4;++i)
        feedback=std::max(feedback,std::abs(d[i]-heavier.history.back().wall_displacement[i]));
    check(feedback>1e-4,"Wall response did not change with fluid inertia");
    p.max_iterations=1;
    reject(p,"Unconverged coupled step accepted");

    p={};
    p.mesh=box(1,1,1);
    p.boundary=[](Point x,double)->Point{return {x[1],0,0};};
    const auto compatible=solve(MPI_COMM_WORLD,p);
    check(compatible.history.front().divergence_l2<1e-12,"Compatible single cell");
    p.boundary=[](Point x,double){return x;};
    reject(p,"Dropped pressure row hid the net boundary flux");
    p={};
    p.mesh=box(2,1,1);
    for(auto& x:p.mesh.vertices) if(x[0]==1) x[0]=.25;
    reject(p,"Overlapping neighbor orientation");
    p.mesh=box(2,2,1);
    const auto quad=p.mesh.cells[0][3];
    p.mesh.cells[0][3]={quad[0],quad[1],quad[2]};
    p.mesh.cells[0].push_back({quad[0],quad[2],quad[3]});
    reject(p,"One-sided subdivision of a shared quadrilateral");
    p.mesh=box(2,1,1);
    p.dt=1;
    p.motion=[](Point x,double t){if(t>0 && x[0]==1) x[0]=.25;return x;};
    reject(p,"One rank inverted an ALE cell");
    p.motion=[](Point x,double t){x[0]*=1-2*t;x[1]*=1-2*t;return x;};
    reject(p,"Intermediate ALE collapse with positive endpoint volumes");
    if(!rank) std::cout<<"ALE shear error="<<shear<<" identity="<<stationary
                       <<" membrane balance="<<balance<<" density response="<<feedback<<'\n';
}
} // namespace

int main(int argc,char** argv) {
    MPI_Init(&argc,&argv);
    int rank,status=0;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    try { verify(rank); }
    catch(const std::exception& e) {
        if(!rank) std::cerr<<e.what()<<'\n';
        status=1;
    }
    MPI_Finalize();
    return status;
}
