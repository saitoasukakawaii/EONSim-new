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

// Solve on two pentagonal prisms sharing a reversed, cyclically shifted
// pentagon. The shared face velocity must be solved even on this small mesh.
void prisms() {
    Problem p;
    for(double z:{0.,.4,1.}) for(const auto& a:std::vector<Point>{
            {0,0,z},{1,0,z},{1.25,.5,z},{.5,1,z},{0,.8,z}})
        p.mesh.vertices.push_back(a);
    for(int k:{0,5}) {
        std::vector<Face> faces{{k+2,k+1,k,k+4,k+3},{k+5,k+6,k+7,k+8,k+9}};
        for(int j=0;j<5;++j) {
            int a=k+j,b=k+(j+1)%5;
            faces.push_back({a,b,b+5,a+5});
        }
        p.mesh.cells.push_back(faces);
    }
    p.boundary=[](Point x,double)->Point{return {x[1],0,0};};
    const auto result=solve(MPI_COMM_WORLD,p);
    bool ok=result.history[0].iterations>0;
    for(const auto& c:result.local)
        ok=ok && c.ids.size()==17 && std::abs(c.mean_velocity[0]-c.center[1])<1e-9
           && std::abs(c.pressure)<1e-9 && std::abs(c.divergence)<1e-9;
    check(ok,"Pentagonal prism patch");
}

// Pressure-balanced parabolic flow. Integrate squared errors exactly on
// cubes using the orthogonal modes 1, X_i and Y^2-h^2/12 about each center.
void convergence(int rank) {
    double previous_u=0,previous_p=0;
    for(int n:{2,3,4}) {
        Problem p;
        p.mesh=box(n,n,n);
        p.viscosity=.1;
        p.tolerance=1e-8;
        p.linear_tolerance=1e-10;
        p.boundary=[](Point x,double)->Point{return {x[1]*x[1],0,0};};
        const auto result=solve(MPI_COMM_WORLD,p);
        const double h2=1./(n*n);
        double error[2]{};
        for(const auto& c:result.local) {
            const double y=c.center[1];
            double du=h2*h2/180;
            for(int d=0;d<3;++d) {
                const double shift=c.mean_velocity[d]-(d==0?y*y+h2/12:0);
                du+=shift*shift;
                for(int j=0;j<3;++j) {
                    const double slope=c.velocity_slope[d][j]-(d==0 && j==1?2*y:0);
                    du+=slope*slope*h2/12;
                }
            }
            const double dp=c.pressure-.2*(c.center[0]-.5);
            error[0]+=c.volume*du;
            error[1]+=c.volume*(dp*dp+.04*h2/12);
        }
        MPI_Allreduce(MPI_IN_PLACE,error,2,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
        const double u=std::sqrt(error[0]),q=std::sqrt(error[1]);
        if(!rank) std::cout<<"parabolic n="<<n<<" projected_velocity_L2="<<u
                           <<" pressure_L2="<<q<<'\n';
        check(u<.05 && q<.04 && result.history.front().divergence_l2<1e-8,
              "Parabolic patch error");
        if(n>2) {
            const double ratio=double(n)/(n-1);
            check(previous_u/u>std::pow(ratio,1.7) && previous_p/q>std::pow(ratio,.8),
                  "Insufficient velocity or pressure convergence");
        }
        previous_u=u;
        previous_p=q;
    }
}

void verify(int rank) {
    prisms();
    convergence(rank);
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
