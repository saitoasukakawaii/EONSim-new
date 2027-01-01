#include "eonsim/vem_flow3d_stokes2.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
using namespace eonsim::flow3d;

void check(bool ok,const char* why) {
    int failed=!ok;
    MPI_Allreduce(MPI_IN_PLACE,&failed,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    if(failed) throw std::runtime_error(why);
}
void reject(const Problem& p,const char* why) {
    bool failed=false;
    try { solve_quadratic_stokes(MPI_COMM_WORLD,p); }
    catch(const std::runtime_error&) { failed=true; }
    check(failed,why);
}
Point exact(Point x,double) {
    const auto [a,b,c]=x;
    return {a*a,-2*a*b+c*c,b*b};
}
double pressure(Point x) {
    return 1.2*(x[0]-.5)-.7*(x[1]-.5)+2.3*(x[2]-.5);
}

// Two hexagonal prisms with opposite winding and cyclically shifted shared
// loops. Only the internal face center and six radial midpoints are free.
Mesh prisms() {
    Mesh m;
    for(double z:{0.,.3,1.}) {
        for(auto x:std::vector<Point>{{0,.5,z},{.25,0,z},{.75,0,z},{1,.5,z},{.75,1,z},{.25,1,z}})
            m.vertices.push_back(x);
    }
    for(int z:{0,6}) {
        std::vector<Face> faces{{z+3,z+2,z+1,z,z+5,z+4},{z+6,z+7,z+8,z+9,z+10,z+11}};
        for(int i=0;i<6;++i) {
            const int a=z+i,b=z+(i+1)%6;
            faces.push_back({a,b,b+6,a+6});
        }
        m.cells.push_back(faces);
    }
    return m;
}
void verify(int rank,Mesh mesh,bool prism) {
    Problem p;
    p.mesh=std::move(mesh);
    p.density=1.25;
    p.viscosity=.2;
    p.convection=false;
    p.boundary=exact;
    // Delta u=(2,2,2), so f=grad p - mu Delta u.
    p.force=[](Point,double)->Point{return {.8,-1.1,1.9};};
    const auto r=solve_quadratic_stokes(MPI_COMM_WORLD,p);
    check(r.history.size()==1&&r.local.size()==r.projections.size(),"Missing P2 field");
    const auto& s=r.history.front();
    double errors[3]{}; // velocity, pressure, virtual divergence
    double mean=0;
    for(std::size_t i=0;i<r.local.size();++i) {
        const auto& a=r.local[i];
        const auto& q=r.projections[i];
        mean+=a.volume*a.pressure;
        if(a.ids.size()!=(prism?74u:50u)||a.positions.size()!=a.ids.size()||
           a.velocity.size()!=a.ids.size()) {
            errors[0]=1;
            continue;
        }
        for(std::size_t j=0;j<a.positions.size();++j) {
            const auto x=a.positions[j],u=exact(x,0),v=q.velocity_at(x);
            for(int d=0;d<3;++d)
                errors[0]=std::max({errors[0],std::abs(v[d]-u[d]),std::abs(a.velocity[j][d]-u[d])});
            errors[1]=std::max(errors[1],std::abs(q.pressure_at(x)-pressure(x)));
            errors[2]=std::max(errors[2],std::abs(q.divergence_at(x)));
        }
        errors[1]=std::max(errors[1],std::abs(a.static_pressure-pressure(a.center)));
    }
    MPI_Allreduce(MPI_IN_PLACE,errors,3,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE,&mean,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    if(!rank) std::cout<<"P2 cells="<<p.mesh.cells.size()<<" krylov="<<s.krylov_iterations
        <<" actions="<<s.jacobian_actions<<" velocity="<<errors[0]<<" pressure="<<errors[1]
        <<" residual="<<s.residual<<" divergence_L2="<<s.divergence_l2
        <<" energy_residual="<<s.energy_residual<<'\n';
    check(errors[0]<1e-9&&errors[1]<1e-8&&errors[2]<1e-9&&std::abs(mean)<1e-12&&
          std::abs(s.volume-(prism?.75:1.))<1e-12&&s.residual<p.tolerance&&
          s.divergence_l2<p.tolerance&&std::abs(s.energy_residual)<1e-9,"Quadratic Stokes patch");
    if(!prism) check(std::abs(s.kinetic_energy-p.density*16/45)<1e-9&&
                     std::abs(s.viscous_dissipation-p.viscosity*20/3)<1e-9,
                     "Projected kinetic energy or exact viscous dissipation");
    check(p.mesh.cells.size()==1 ? !s.jacobian_actions :
          s.krylov_iterations>0&&s.jacobian_actions>s.krylov_iterations,"Missing matrix-free actions");
}
// A divergence-free harmonic cubic with zero pressure and body force.
// Four Gauss points in each direction integrate the squared P2 projection
// error (degree six), its broken H1 seminorm and the P1 pressure exactly.
void harmonic(int rank) {
    const double a=std::sqrt((3+2*std::sqrt(6./5))/7),b=std::sqrt((3-2*std::sqrt(6./5))/7);
    const double outer=(18-std::sqrt(30.))/36,inner=(18+std::sqrt(30.))/36;
    const double node[]={-a,-b,b,a},weight[]={outer,inner,inner,outer};
    double previous[3]{};
    for(int n:{2,3,4}) {
        Problem p;
        p.mesh=box(n,n,n);
        p.convection=false;
        p.boundary=[](Point x,double)->Point {
            return {x[1]*(x[1]*x[1]-3*x[2]*x[2]),0,0};
        };
        const auto r=solve_quadratic_stokes(MPI_COMM_WORLD,p);
        double error[3]{};
        const double half=.5/n;
        for(const auto& q:r.projections) {
            for(int i=0;i<4;++i) for(int j=0;j<4;++j) for(int k=0;k<4;++k) {
                const double w=half*half*half*weight[i]*weight[j]*weight[k];
                const Point delta{half*node[i],half*node[j],half*node[k]};
                const Point x{q.center[0]+delta[0],q.center[1]+delta[1],q.center[2]+delta[2]};
                const auto u=q.velocity_at(x),v=p.boundary(x,0);
                const Point grad{0,3*(x[1]*x[1]-x[2]*x[2]),-6*x[1]*x[2]};
                const double X=delta[0]/q.h,Y=delta[1]/q.h,Z=delta[2]/q.h;
                for(int d=0;d<3;++d) {
                    const auto c=q.velocity.data()+10*d;
                    const Point g{c[1]+2*c[4]*X+c[5]*Y+c[6]*Z,
                                  c[2]+c[5]*X+2*c[7]*Y+c[8]*Z,
                                  c[3]+c[6]*X+c[8]*Y+2*c[9]*Z};
                    error[0]+=w*(u[d]-v[d])*(u[d]-v[d]);
                    for(int t=0;t<3;++t) {
                        const double dg=g[t]/q.h-(d==0?grad[t]:0);
                        error[1]+=w*dg*dg;
                    }
                }
                const double pressure=q.pressure_at(x);
                error[2]+=w*pressure*pressure;
            }
        }
        MPI_Allreduce(MPI_IN_PLACE,error,3,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
        for(auto& e:error) e=std::sqrt(e);
        const auto& s=r.history.front();
        if(!rank) std::cout<<"harmonic n="<<n<<" krylov="<<s.krylov_iterations
            <<" velocity_L2="<<error[0]<<" velocity_H1_seminorm="<<error[1]
            <<" pressure_L2="<<error[2]<<" div_L2="<<s.divergence_l2<<'\n';
        check(error[0]>0&&error[0]<.01&&error[1]>0&&error[1]<.16&&error[2]>0&&error[2]<.022&&
              s.divergence_l2<p.tolerance&&s.residual<p.tolerance,"Harmonic Stokes error");
        if(n>2) {
            const double ratio=double(n)/(n-1);
            double rate[3];
            for(int j=0;j<3;++j) rate[j]=std::log(previous[j]/error[j])/std::log(ratio);
            if(!rank) std::cout<<"orders u_L2="<<rate[0]<<" u_H1="<<rate[1]<<" p_L2="<<rate[2]<<'\n';
            // This symmetric case may converge faster in pressure than
            // generic P1 approximation. Require only near-second order.
            check(rate[0]>2.8&&rate[1]>1.8&&rate[2]>1.8,"Harmonic Stokes convergence");
        }
        std::copy(error,error+3,previous);
    }
}

void invalid() {
    Problem p;
    p.mesh=box(2,1,1);
    reject(p,"Convection accepted by Stokes");
    p.convection=false;
    p.boundary=[](Point x,double){return x;};
    reject(p,"Incompatible boundary divergence");
    p.boundary={};
    p.force=[](Point x,double)->Point{
        return {0,x[0]>.5?std::numeric_limits<double>::infinity():0,0};
    };
    reject(p,"Nonfinite force on one rank");
    p.force={};
    for(auto& x:p.mesh.vertices) if(x[0]==1) x[0]=.25;
    reject(p,"Inconsistent shared face orientation");
    p.mesh=box(2,2,1);
    const auto f=p.mesh.cells[0][3];
    p.mesh.cells[0][3]={f[0],f[1],f[2]};
    p.mesh.cells[0].push_back({f[0],f[2],f[3]});
    reject(p,"One-sided face split");
    p.mesh=box(1,1,1);
    p.boundary=[](Point x,double)->Point{
        return {0,0,x==Point{.25,.25,0}?std::numeric_limits<double>::quiet_NaN():0};
    };
    reject(p,"Invalid radial midpoint boundary data");
}
} // namespace

int main(int argc,char** argv) {
    MPI_Init(&argc,&argv);
    int rank,status=0;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    try {
        auto mesh=box(2,2,2);
        for(auto& x:mesh.vertices) if(x==Point{.5,.5,.5}) x={.57,.45,.54};
        verify(rank,std::move(mesh),false);
        verify(rank,prisms(),true);
        verify(rank,box(1,1,1),false);
        harmonic(rank);
        invalid();
    } catch(const std::exception& e) {
        if(!rank) std::cerr<<e.what()<<'\n';
        status=1;
    }
    MPI_Finalize();
    return status;
}
