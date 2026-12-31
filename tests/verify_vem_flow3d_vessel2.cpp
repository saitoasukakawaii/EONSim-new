#include "eonsim/vem_flow3d_transient2.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <stdexcept>

namespace {
using namespace eonsim::flow3d;
void check(bool ok,const char* message) {
    int bad=!ok;
    MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    if(bad) throw std::runtime_error(message);
}
double maximum(double x) {
    MPI_Allreduce(MPI_IN_PLACE,&x,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
    return x;
}
double dot(const Vector& x,const Vector& y) {
    return std::inner_product(x.begin(),x.end(),y.begin(),0.);
}
Problem pulse(bool sectors) {
    Problem p;
    p.mesh=tube(8,2,1,3,sectors);
    p.vessel=vessel(1,.15,3,1.1,2,4);
    p.dt=.04;
    p.steps=2;
    p.viscosity=.15;
    p.linear_tolerance=1e-11;
    p.boundary=[](Point x,double t)->Point {
        return {0,0,(1-x[0]*x[0]-x[1]*x[1])*(x[2]==0?.3*t:.1*t)};
    };
    return p;
}

// Tiny reference only. Probe all shell columns so we can independently
// check insertion of duplicate rows and the approximate block matrix.
Update columns(MPI_Comm comm,int n,int primal,const Action& op,const std::vector<Entry>& pc,
               const std::vector<Term>& rhs,const Face& ids,double tolerance) {
    check(n-primal==2&&primal>48&&n<160,"Unexpected P2 vessel field layout");
    Vector full(n*n),aux(n*n);
    for(auto e:pc) aux[n*e.row+e.col]+=e.value;
    std::vector<Entry> jac;
    Vector x(ids.size());
    for(int j=0;j<n;++j) {
        for(std::size_t k=0;k<ids.size();++k) x[k]=(ids[k]==j);
        for(auto e:op(x)) {
            full[n*e.row+j]+=e.value;
            jac.push_back({e.row,j,e.value});
        }
    }
    MPI_Allreduce(MPI_IN_PLACE,full.data(),n*n,MPI_DOUBLE,MPI_SUM,comm);
    MPI_Allreduce(MPI_IN_PLACE,aux.data(),n*n,MPI_DOUBLE,MPI_SUM,comm);
    double symmetry=0,diff=0,wall=0;
    bool ok=true;
    for(int i=0;i<n;++i) {
        ok=ok&&(i<primal?aux[i*n+i]>0:aux[i*n+i]==0);
        for(int j=0;j<n;++j) {
            symmetry=std::max(symmetry,std::abs(aux[i*n+j]-aux[j*n+i]));
            diff=std::max(diff,std::abs(aux[i*n+j]-full[i*n+j]));
            if(j>=primal) {
                ok=ok&&std::abs(full[i*n+j]-aux[i*n+j])<1e-11;
                if(i>=primal-48) wall=std::max(wall,std::abs(aux[i*n+j]));
            }
        }
    }
    check(ok&&symmetry<1e-10&&wall>1e-5&&diff>1e-7,"P2 block preconditioner or pressure coupling");
    return distributed_solve(comm,n,jac,rhs,ids,tolerance);
}
void verify(int rank,bool sectors) {
    auto p=pulse(sectors);
    const auto& w=*p.vessel;
    const auto r=solve_quadratic_transient(MPI_COMM_WORLD,p);
    Vector d(w.size),v(w.size);
    double div=0,force=0,balance=0,work=0,grid=0,energy=0,trace=0,pressure=0;
    int krylov=0;
    for(const auto& h:r.history) {
        Vector dv=h.wall_velocity;
        for(int i=0;i<w.size;++i) {
            d[i]+=p.dt*dv[i];
            dv[i]-=v[i];
        }
        v=h.wall_velocity;
        const auto f=w.force(d),inertia=w.mass(dv);
        for(int i=0;i<w.size;++i) {
            force=std::max(force,std::abs(f[i]+inertia[i]/p.dt-h.fluid_on_wall[i]));
            if(i>=24) force=std::max(force,std::abs(h.fluid_on_wall[i]));
        }
        const double next=h.kinetic_energy+w.energy(d)+.5*dot(v,w.mass(v));
        // Remove the mesh part of convection and close the balance with
        // the independently integrated boundary sweep, not mass_change_power.
        balance=std::max(balance,std::abs((next-energy)/p.dt+h.viscous_dissipation+
            h.be_dissipation+h.wall_be_dissipation+h.convective_power-h.mesh_power-
            h.mesh_boundary_power-h.prescribed_power));
        energy=next;
        div=std::max(div,h.divergence_l2);
        grid=std::max(grid,std::abs(h.grid_power_defect));
        work=std::max(work,std::abs(dot(v,h.fluid_on_wall)));
        krylov+=h.krylov_iterations;
        check(h.power_defect<1e-11&&h.gcl<1e-11&&h.volume>6*std::sqrt(2.)&&
              h.wall_strain_energy>1e-10&&h.residual<p.tolerance&&h.jacobian_actions>0&&
              h.prescribed_power>0&&std::abs(d[0])>1e-6&&std::abs(d[24])>1e-6&&
              std::abs(d[2])>1e-6,"Incomplete P2 vessel response");
    }
    for(std::size_t i=0;i<r.local.size();++i) {
        const auto& c=r.local[i];
        for(int j=1;j<4;++j) pressure=std::max(pressure,std::abs(r.projections[i].pressure[j]));
        for(std::size_t j=0;j<c.ids.size();++j) {
            if(std::size_t(c.ids[j])>=p.mesh.vertices.size()) continue;
            const auto a=p.mesh.vertices[c.ids[j]];
            if(std::hypot(a[0],a[1])<.99) continue;
            for(int k=0;k<3;++k) {
                const auto weights=w.trace(a,k);
                trace=std::max({trace,std::abs(c.positions[j][k]-a[k]-dot(weights,d)),
                                std::abs(c.velocity[j][k]-dot(weights,v))});
            }
        }
    }
    trace=maximum(trace);
    pressure=maximum(pressure);
    if(!rank) std::cout<<"P2 vessel cells="<<p.mesh.cells.size()<<" krylov="<<krylov
        <<" div_L2="<<div<<" trace="<<trace<<" force="<<force<<" grid="<<grid<<" work="<<work
        <<" energy="<<balance<<" pressure_modes="<<pressure<<std::endl;
    check(div<p.tolerance&&trace<1e-11&&force<1e-8&&grid<1e-10&&balance<1e-8&&
          work>1e-6&&pressure>1e-6,"P2 FSI continuity, kinematics or mechanical balance");
    if(!sectors) {
        const auto ref=solve_quadratic_transient(MPI_COMM_WORLD,p,columns);
        p.vessel=vessel(1,.15,3,1.1,20,40);
        const auto stiff=solve_quadratic_transient(MPI_COMM_WORLD,p);
        double diff=0,response=0;
        for(std::size_t i=0;i<r.local.size();++i) {
            const auto& a=r.projections[i];
            const auto& b=ref.projections[i];
            for(int k=0;k<4;++k) diff=std::max(diff,std::abs(a.pressure[k]-b.pressure[k]));
            for(int k=0;k<30;++k) diff=std::max(diff,std::abs(a.velocity[k]-b.velocity[k]));
            response=std::max(response,std::abs(a.pressure[0]-stiff.projections[i].pressure[0]));
        }
        for(int j=0;j<w.size;++j)
            diff=std::max(diff,std::abs(v[j]-ref.history.back().wall_velocity[j]));
        diff=maximum(diff);
        response=maximum(response);
        if(!rank) std::cout<<"P2 assembled difference="<<diff<<" stiffness response="<<response<<std::endl;
        check(diff<1e-7&&response>1e-5,"P2 reference or bidirectional feedback");
    }
}
} // namespace
int main(int argc,char** argv) {
    MPI_Init(&argc,&argv);
    int rank=0,status=0;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    try {
        verify(rank,false);
        verify(rank,true);
    } catch(const std::exception& e) {
        if(!rank) std::cerr<<e.what()<<'\n';
        status=1;
    }
    MPI_Finalize();
    return status;
}
