#include "eonsim/vem_flow3d.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <stdexcept>

namespace {
using namespace eonsim::flow3d;
void check(bool ok,const char* why) {
    int error=!ok;
    MPI_Allreduce(MPI_IN_PLACE,&error,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    if(error) throw std::runtime_error(why);
}
double maximum(double value) {
    MPI_Allreduce(MPI_IN_PLACE,&value,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
    return value;
}
double dot(const Vector& a,const Vector& b) {
    return std::inner_product(a.begin(),a.end(),b.begin(),0.);
}

Problem pulse(bool split) {
    Problem p;
    p.mesh=tube(8,2,1,3,split);
    p.vessel=vessel(1,.15,3,1.1,2,4);
    p.dt=.04;
    p.steps=2;
    p.viscosity=.15;
    p.tolerance=1e-8;
    p.linear_tolerance=1e-10;
    p.pressure_robust=p.rotational=p.energy_balanced_ale=true;
    // End sections are prescribed. Excess inlet flux must move the
    // unforced wall through the common pressure and no-slip constraint.
    p.boundary=[](Point x,double t)->Point {
        return {0,0,(1-x[0]*x[0]-x[1]*x[1])*(x[2]==0?.3*t:.1*t)};
    };
    return p;
}

void compare(int rank,bool split) {
    auto p=pulse(split);
    const auto& w=*p.vessel;
    auto a=solve(MPI_COMM_WORLD,p);
    auto b=solve_matrix_free(MPI_COMM_WORLD,p);
    double balance=0,trace=0,diff=0,old_energy=0,div=0,energy=0,work=0,grid=0;
    Vector previous(w.size);
    int actions=0;
    for(std::size_t i=0;i<b.history.size();++i) {
        const auto& ref=a.history.at(i);
        const auto& s=b.history[i];
        const auto& v=s.wall_velocity;
        const auto& d=s.wall_displacement;
        Vector dv=v;
        for(int j=0;j<w.size;++j) dv[j]-=previous[j];
        const auto impulse=w.mass(dv),internal=w.force(d);
        for(int j=0;j<w.size;++j) {
            balance=std::max(balance,std::abs(impulse[j]/p.dt+internal[j]-s.fluid_on_wall[j]));
            diff=std::max({diff,std::abs(v[j]-ref.wall_velocity[j]),
                          std::abs(d[j]-ref.wall_displacement[j]),
                          std::abs(s.fluid_on_wall[j]-ref.fluid_on_wall[j])});
            if(j>=24) balance=std::max(balance,std::abs(s.fluid_on_wall[j]));
        }
        const double solid=.5*dot(v,w.mass(v))+w.energy(d);
        const double current=s.kinetic_energy+solid;
        work=std::max(work,std::abs(dot(v,s.fluid_on_wall)));
        energy=std::max(energy,std::abs((current-old_energy)/p.dt+s.be_dissipation+
            s.wall_be_dissipation+s.viscous_dissipation+s.boundary_power-s.mesh_boundary_power
            -s.prescribed_power));
        old_energy=current;
        previous=v;
        div=std::max(div,s.divergence_l2);
        grid=std::max(grid,std::abs(s.grid_power_defect));
        actions+=s.jacobian_actions;
        check(s.power_defect<1e-11 && s.residual<p.tolerance && s.gcl<1e-11 &&
              s.wall_strain_energy>1e-10 && s.prescribed_power>0 &&
              std::abs(s.wall_energy-solid)<1e-11 && std::abs(s.energy_residual)<1e-8 &&
              s.volume>6*std::sqrt(2.) && std::abs(d[0])>1e-6 && std::abs(d[24])>1e-6 &&
              std::abs(d[2])>1e-6 && s.jacobian_actions>0 && !ref.jacobian_actions,
              "Missing solid response or inconsistent vessel diagnostics");
    }
    const auto& state=b.history.back();
    for(std::size_t i=0;i<b.local.size();++i) {
        const auto& ref=a.local.at(i);
        const auto& c=b.local[i];
        diff=std::max(diff,std::abs(c.pressure-ref.pressure));
        for(std::size_t j=0;j<c.ids.size();++j) {
            for(int d=0;d<3;++d)
                diff=std::max(diff,std::abs(c.velocity[j][d]-ref.velocity[j][d]));
            if(std::size_t(c.ids[j])>=p.mesh.vertices.size()) continue;
            const auto x=p.mesh.vertices[c.ids[j]];
            if(std::hypot(x[0],x[1])<.99) continue;
            for(int d=0;d<3;++d) {
                const auto t=w.trace(x,d);
                trace=std::max({trace,std::abs(c.positions[j][d]-x[d]-dot(t,state.wall_displacement)),
                                std::abs(c.velocity[j][d]-dot(t,state.wall_velocity))});
            }
        }
    }
    diff=maximum(diff);
    trace=maximum(trace);
    if(!rank) std::cout<<"cells="<<p.mesh.cells.size()<<" actions="<<actions<<" diff="<<diff
        <<" div="<<div<<" trace="<<trace<<" force="<<balance<<" energy="<<energy
        <<" grid="<<grid<<" interface_work="<<work<<std::endl;
    check(diff<1e-7 && div<1e-8 && trace<1e-11 && balance<1e-8 && energy<1e-8 &&
          grid<1e-11 && work>1e-6,"Vessel kinematics, force or mechanical work mismatch");
    if(!split) {
        p.vessel=vessel(1,.15,3,1.1,20,40);
        const auto stiff=solve_matrix_free(MPI_COMM_WORLD,p);
        double response=0;
        for(std::size_t i=0;i<b.local.size();++i)
            response=std::max(response,std::abs(b.local[i].static_pressure-stiff.local[i].static_pressure));
        check(maximum(response)>1e-5,"Fluid pressure insensitive to wall stiffness");
    }
}

void reject(Problem p) {
    bool rejected=false;
    try { solve_matrix_free(MPI_COMM_WORLD,p); }
    catch(const std::runtime_error&) { rejected=true; }
    check(rejected,"Accepted inconsistent vessel data");
}
} // namespace

int main(int argc,char** argv) {
    MPI_Init(&argc,&argv);
    int rank=0,status=0;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    try {
        compare(rank,false);
        compare(rank,true);
        auto p=pulse(false);
        p.wall=membrane(1,1);
        reject(p);
        p.wall.reset();
        p.boundary=[](Point,double)->Point{return {0,0,1};};
        reject(p);
        p.boundary={};
        p.mesh.vertices[0][0]=.8;
        reject(p);
    } catch(const std::exception& e) {
        if(!rank) std::cerr<<e.what()<<'\n';
        status=1;
    }
    MPI_Finalize();
    return status;
}
