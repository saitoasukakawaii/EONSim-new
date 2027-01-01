#include "eonsim/vem_flow3d.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace eonsim::flow3d;
void compare(int rank,const char* name,const Problem& p) {
    const auto a=solve(MPI_COMM_WORLD,p);
    const auto b=solve_matrix_free(MPI_COMM_WORLD,p);
    double error=0;
    int actions=0;
    auto delta=[&](double x,double y) {
        error=std::max(error,std::abs(x-y)/(1+std::abs(x)));
    };
    for(std::size_t i=0;i<a.history.size();++i) {
        const auto& r=a.history[i];
        const auto& s=b.history.at(i);
        if(s.residual>p.tolerance || s.divergence_l2>p.tolerance || r.jacobian_actions ||
           s.jacobian_actions<s.krylov_iterations || s.power_defect>1e-11) error=1;
        actions+=s.jacobian_actions;
        delta(r.kinetic_energy,s.kinetic_energy);
        delta(r.convective_power,s.convective_power);
        for(std::size_t j=0;j<r.wall_velocity.size();++j) {
            delta(r.wall_velocity[j],s.wall_velocity.at(j));
            delta(r.wall_displacement[j],s.wall_displacement.at(j));
            delta(r.fluid_on_wall[j],s.fluid_on_wall.at(j));
        }
    }
    for(std::size_t i=0;i<a.local.size();++i) {
        const auto& x=a.local[i];
        const auto& y=b.local.at(i);
        delta(x.pressure,y.pressure);
        delta(x.static_pressure,y.static_pressure);
        for(std::size_t j=0;j<x.velocity.size();++j) for(int d=0;d<3;++d)
            delta(x.velocity[j][d],y.velocity.at(j)[d]);
    }
    MPI_Allreduce(MPI_IN_PLACE,&error,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
    if(!rank) std::cout<<name<<" actions="<<actions<<" relative_difference="<<error<<std::endl;
    if(!actions || error>2e-8) throw std::runtime_error("Assembled and matrix-free updates differ");
}
void verify(int rank) {
    Problem p;
    p.mesh=box(2,2,2);
    p.viscosity=.3;
    p.force=[](Point x,double)->Point{return {2*x[1],-x[0],x[2]*x[2]};};
    compare(rank,"steady",p);
    p.pressure_robust=p.rotational=p.energy_balanced_ale=true;
    p.dt=.05;
    p.steps=2;
    p.motion=[](Point x,double t) {
        if(x==Point{.5,.5,.5}) x[0]+=.3*t;
        return x;
    };
    compare(rank,"rotational-ale",p);
    p.motion={};
    p.force={};
    p.mesh=box(3,3,1);
    p.wall=membrane(1,3);
    p.wall_load=[](double)->Vector{return {.2,-.1,.05,-.05};};
    p.linear_tolerance=1e-10;
    p.tolerance=1e-8;
    compare(rank,"membrane",p);
}
}
int main(int argc,char** argv) {
    MPI_Init(&argc,&argv);
    int rank=0,status=0;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    try { verify(rank); }
    catch(const std::exception& e) {
        if(!rank) std::cerr<<e.what()<<'\n';
        status=1;
    }
    MPI_Finalize();
    return status;
}
