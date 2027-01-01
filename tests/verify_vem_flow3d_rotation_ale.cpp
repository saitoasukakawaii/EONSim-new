#include "eonsim/vem_flow3d.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <stdexcept>

namespace {
using namespace eonsim::flow3d;

void check(bool ok,const char* reason) {
    int failed=!ok;
    MPI_Allreduce(MPI_IN_PLACE,&failed,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    if(failed) throw std::runtime_error(reason);
}

double maximum(double value) {
    MPI_Allreduce(MPI_IN_PLACE,&value,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
    return value;
}

Problem moving_box() {
    Problem p;
    p.mesh=box(2,2,2);
    p.pressure_robust=p.rotational=true;
    p.density=1.25;
    p.viscosity=.15;
    p.dt=.05;
    p.steps=3;
    p.tolerance=1e-10;
    return p;
}

Problem expanding_shear(double b) {
    auto p=moving_box();
    p.initial=p.boundary=[b](Point x,double)->Point{return {x[1],b,0};};
    p.force=[](Point x,double)->Point{return {2*x[1],2*x[0],3*x[2]*x[2]};};
    p.motion=[](Point x,double t){x[1]*=1+.4*t;return x;};
    return p;
}

// u=(y,b,0) on 0<y<H(t). The pressure -rho*b*x cancels the physical
// acceleration. Add grad(2xy+z^3) and verify the P0 Bernoulli averages.
// The through-flow case also has a nonzero exact kinetic boundary flux.
void shear(int rank,double b) {
    const auto p=expanding_shear(b);
    const auto r=solve(MPI_COMM_WORLD,p);
    double error=0;
    const double rho=p.density;
    for(const auto& s:r.history) {
        const double h=1+.4*s.time,old=h-.4*p.dt;
        const double mesh=-rho*.4*h*h/3,boundary=rho*b*h*h/2;
        error=std::max({error,std::abs(s.volume-h),std::abs(s.rotation_power),
            std::abs(s.mesh_power-mesh),std::abs(s.boundary_power-boundary),
            std::abs(s.convective_power-mesh-boundary),
            std::abs(s.mesh_boundary_power-rho*.2*(h*h+b*b)),std::abs(s.energy_residual),
            std::abs(s.mass_change_power-rho*.2*(old*old/3+b*b)),
            std::abs(s.be_dissipation-rho*.16*p.dt*h/6),
            std::abs(s.viscous_dissipation-p.viscosity*h),
            std::abs(s.kinetic_energy-.5*rho*h*(h*h/3+b*b))});
        check(s.gcl<1e-12 && s.divergence_l2<=p.tolerance,"Moving shear geometry or continuity");
    }
    const double h=1+.4*p.steps*p.dt;
    for(const auto& c:r.local) {
        const auto [x,y,z]=c.center;
        const double physical=2*x*y+z*z*z+z/16-h/2-.25-rho*b*(x-.5);
        const double pressure=physical+.5*rho*(y*y+h*h/48-h*h/3);
        error=std::max({error,std::abs(c.pressure-pressure),std::abs(c.static_pressure-physical)});
        for(std::size_t i=0;i<c.velocity.size();++i) {
            const auto u=c.velocity[i];
            error=std::max(error,std::hypot(u[0]-c.positions[i][1],u[1]-b,u[2]));
        }
    }
    error=maximum(error);
    if(!rank) std::cout<<"moving_shear b="<<b<<" max_error="<<error<<'\n';
    check(error<1e-8,"Rotational ALE shear or energy terms");
}

// The balanced inertia and transport on a stretching grid are not
// individually exact at the endpoint. Measure the temporal error at T=.2.
void refinement(int rank) {
    auto p=expanding_shear(.3);
    p.energy_balanced_ale=true;
    double last_u=0,last_p=0;
    for(int steps:{2,4,8,16}) {
        p.dt=.2/steps;
        p.steps=steps;
        const auto r=solve(MPI_COMM_WORLD,p);
        double velocity=0,pressure=0;
        for(const auto& c:r.local) {
            const auto [x,y,z]=c.center;
            const double exact=2*x*y+z*z*z+z/16-1.08/2-.25-p.density*.3*(x-.5);
            pressure=std::max(pressure,std::abs(c.static_pressure-exact));
            for(std::size_t i=0;i<c.velocity.size();++i) {
                const auto u=c.velocity[i];
                velocity=std::max(velocity,std::hypot(u[0]-c.positions[i][1],u[1]-.3,u[2]));
            }
        }
        velocity=maximum(velocity);
        pressure=maximum(pressure);
        if(!rank) std::cout<<"dt="<<p.dt<<" velocity_error="<<velocity
                           <<" static_pressure_error="<<pressure<<'\n';
        for(const auto& s:r.history)
            check(std::abs(s.grid_power_defect)<1e-10 && std::abs(s.energy_residual)<1e-8 &&
                  s.divergence_l2<=p.tolerance,"Stretching mesh power or continuity");
        check(velocity<1e-4 && pressure<.004 &&
              (steps==2 || (1.85*velocity<last_u && 1.85*pressure<last_p)),
              "Balanced ALE time refinement");
        last_u=velocity;
        last_p=pressure;
    }
}

// The mesh translates while the Eulerian shear stays steady. Its values
// at material grid nodes change, so this tests both inertia and transport.
void translate(int rank) {
    auto p=moving_box();
    p.energy_balanced_ale=true;
    p.motion=[](Point x,double t){x[1]+=.4*t;return x;};
    p.initial=p.boundary=[](Point x,double)->Point{return {x[1],0,0};};
    const auto r=solve(MPI_COMM_WORLD,p);
    double error=0;
    for(const auto& s:r.history) {
        const double power=p.density*.4*(.5+.4*s.time);
        error=std::max({error,std::abs(s.energy_residual),std::abs(s.grid_power_defect),
                        std::abs(s.mesh_power+power),std::abs(s.mesh_boundary_power-power)});
    }
    for(const auto& c:r.local) {
        error=std::max(error,std::abs(c.static_pressure));
        for(std::size_t i=0;i<c.velocity.size();++i) {
            const auto u=c.velocity[i];
            error=std::max(error,std::hypot(u[0]-c.positions[i][1],u[1],u[2]));
        }
    }
    error=maximum(error);
    if(!rank) std::cout<<"translating_shear max_error="<<error<<'\n';
    check(error<1e-8,"Balanced ALE shear on translating grid");
}

Point warp(Point x,double t) {
    if(x==Point{.5,.5,.5}) {
        x[0]+=.5*t;
        x[1]-=.2*t;
        x[2]+=.3*t;
    }
    return x;
}

void uniform(bool balanced,bool expanding) {
    auto p=moving_box();
    p.energy_balanced_ale=balanced;
    p.initial=p.boundary=[](Point,double)->Point{return {.25,-.1,.2};};
    p.motion=[expanding](Point x,double t) {
        x=warp(x,t);
        if(expanding) for(int d=0;d<3;++d) x[d]*=1+.2*(d+1)*t;
        return x;
    };
    const auto volume=[expanding](double t) {
        return expanding?(1+.2*t)*(1+.4*t)*(1+.6*t):1.;
    };
    const auto r=solve(MPI_COMM_WORLD,p);
    double error=0;
    for(const auto& c:r.local) {
        error=std::max({error,std::abs(c.pressure),std::abs(c.static_pressure)});
        for(auto u:c.velocity) error=std::max(error,std::hypot(u[0]-.25,u[1]+.1,u[2]-.2));
    }
    const double density=.5*p.density*(.25*.25+.01+.04);
    for(const auto& s:r.history) {
        const double vol=volume(s.time),previous=volume(s.time-p.dt);
        error=std::max({error,s.gcl,std::abs(s.volume-vol),std::abs(s.mesh_power),
                        std::abs(s.mass_change_power-density*(vol-previous)/p.dt),
                        std::abs(s.kinetic_energy-density*vol),std::abs(s.energy_residual),
                        std::abs(s.grid_power_defect)});
    }
    check(maximum(error)<1e-10,"Rotational ALE free-stream preservation");
}

void uniform_and_identity() {
    uniform(false,false);
    uniform(true,false);
    uniform(true,true);
    auto p=moving_box();
    p.force=[](Point x,double t)->Point{return {x[1],t*x[2],-x[0]};};
    const auto fixed=solve(MPI_COMM_WORLD,p);
    p.motion=[](Point x,double){return x;};
    const auto identity=solve(MPI_COMM_WORLD,p);
    double error=0;
    for(std::size_t j=0;j<fixed.local.size();++j) {
        const auto& a=fixed.local[j];
        const auto& b=identity.local.at(j);
        error=std::max(error,std::abs(a.pressure-b.pressure));
        for(std::size_t i=0;i<a.velocity.size();++i) for(int d=0;d<3;++d)
            error=std::max(error,std::abs(a.velocity[i][d]-b.velocity[i][d]));
    }
    check(error<1e-9 && identity.history.back().kinetic_energy>1e-9,"Identity ALE mismatch");
}

double dot(const Vector& x,const Vector& y) {
    return std::inner_product(x.begin(),x.end(),y.begin(),0.);
}

// On the moving top, u=(0,0,w) and n_z dS=dx dy. The triangle average
// of a linear trace cubed is the complete homogeneous cubic of its three
// nodal values divided by ten. Integrate in the undeformed square.
double membrane_flux(const Problem& p,const Vector& v) {
    const auto w=[&](int i,int j){return dot(p.wall->basis(i/3.,j/3.),v);};
    double sum=0;
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
        const double a[]={w(i,j),w(i+1,j),w(i+1,j+1),w(i,j+1)};
        const double center=(a[0]+a[1]+a[2]+a[3])/4;
        for(int k=0;k<4;++k) {
            const double q[]={a[k],a[(k+1)%4],center};
            for(int l=0;l<3;++l) for(int m=l;m<3;++m) for(int n=m;n<3;++n)
                sum+=q[l]*q[m]*q[n];
        }
    }
    return .5*p.density*sum/(36*10);
}

double quadratic(const Vector& a,const Vector& x) {
    double result=0;
    for(std::size_t i=0;i<x.size();++i) for(std::size_t j=0;j<x.size();++j)
        result+=x[i]*a[i*x.size()+j]*x[j];
    return result;
}

// An unforced vortex on a moving interior mesh. Evaluate the initial mass
// norm on the eight original congruent cells, independently of the solver.
void vortex(int rank) {
    auto p=moving_box();
    p.energy_balanced_ale=true;
    p.motion=warp;
    p.initial=[](Point a,double)->Point {
        const auto [x,y,z]=a;
        const double X=x*(1-x),Y=y*(1-y),w=256*X*Y*z*(1-z);
        return {w*X*(1-2*y),-w*Y*(1-2*x),0};
    };
    auto unit=box(1,1,1);
    for(auto& x:unit.vertices) for(double& a:x) a*=.5;
    const auto e=element(unit.vertices,unit.cells.front());
    double initial=0;
    for(int i=0;i<8;++i) {
        Vector u;
        for(auto x:e.nodes) {
            for(int d=0;d<3;++d) x[d]+=.5*((i>>d)&1);
            const auto v=p.initial(x,0);
            u.insert(u.end(),v.begin(),v.end());
        }
        initial+=.5*p.density*quadratic(e.mass,u);
    }
    const auto r=solve(MPI_COMM_WORLD,p);
    double previous=initial,defect=0;
    for(const auto& s:r.history) {
        const double loss=(previous-s.kinetic_energy)/p.dt;
        defect=std::max(defect,std::abs(loss-s.viscous_dissipation-s.be_dissipation));
        check(loss>0 && s.kinetic_energy>0 && s.viscous_dissipation>0 && s.be_dissipation>0 &&
              std::abs(s.energy_residual)<1e-9 && std::abs(s.grid_power_defect)<1e-10 &&
              std::abs(s.mesh_power-s.mass_change_power)<1e-10 && std::abs(s.boundary_power)<1e-12,
              "Unforced vortex lost positivity or mesh energy balance");
        previous=s.kinetic_energy;
    }
    if(!rank) std::cout<<"vortex_initial="<<initial<<" final="<<previous<<" defect="<<defect<<'\n';
    check(defect<1e-9,"Vortex kinetic energy loss did not equal viscous and temporal dissipation");
}

void membrane_balance(int rank,bool balanced) {
    auto p=moving_box();
    p.energy_balanced_ale=balanced;
    p.mesh=box(3,3,2);
    p.wall=membrane(1,3);
    p.wall_load=[](double t)->Vector{return {1+.5*t,-.5,.25,-.25};};
    const auto r=solve(MPI_COMM_WORLD,p);
    const auto energy=[&](const Vector& v,const Vector& d) {
        return .5*(quadratic(p.wall->mass,v)+quadratic(p.wall->stiffness,d));
    };
    Vector v0(4),d0(4);
    double e0=0,balance=0,flux_error=0,peak_flux=0,peak_transfer=0,peak_mass=0;
    double leakage=0,total=0;
    for(const auto& s:r.history) {
        const auto& v=s.wall_velocity;
        const auto& d=s.wall_displacement;
        Vector dv(4),dd(4);
        for(int i=0;i<4;++i) {
            dv[i]=v[i]-v0[i];
            dd[i]=d[i]-d0[i];
        }
        const double flux=membrane_flux(p,v),transfer=dot(v,s.fluid_on_wall);
        const double storage_loss=(s.kinetic_energy-e0)/p.dt+s.viscous_dissipation+s.be_dissipation;
        const double fluid=storage_loss+s.convective_power-s.mass_change_power;
        const double wall=(energy(v,d)-energy(v0,d0)+energy(dv,dd))/p.dt
                         -dot(v,p.wall_load(s.time));
        balance=std::max({balance,std::abs(fluid+transfer),std::abs(fluid+wall),
            std::abs(s.energy_residual),std::abs(s.wall_energy-energy(v,d)),
            std::abs(s.wall_load_power-dot(v,p.wall_load(s.time))),
            std::abs(s.wall_be_dissipation-energy(dv,dd)/p.dt),
            std::abs(s.mesh_boundary_power-flux),
            std::abs(s.grid_power_defect-(s.mesh_power+flux-s.mass_change_power))});
        // Check the grid cancellation against the independently integrated
        // membrane flux. Total mechanical energy needs no grid correction.
        leakage=std::max(leakage,std::abs(s.mesh_power+flux-s.mass_change_power));
        total=std::max(total,std::abs(storage_loss+wall));
        flux_error=std::max(flux_error,std::abs(s.boundary_power-flux));
        peak_flux=std::max(peak_flux,std::abs(flux));
        peak_transfer=std::max(peak_transfer,std::abs(transfer));
        peak_mass=std::max(peak_mass,std::abs(s.mass_change_power));
        check(std::abs(s.rotation_power)<1e-12 && s.power_defect<1e-12 &&
              std::abs(s.convective_power-s.rotation_power-s.mesh_power-s.boundary_power)<1e-12 &&
              s.gcl<1e-12 && std::abs(s.volume-1)<1e-9 && s.divergence_l2<=p.tolerance &&
              s.kinetic_energy>0 && s.viscous_dissipation>0 && s.be_dissipation>0,
              "Rotational membrane power split, geometry or continuity");
        v0=v;
        d0=d;
        e0=s.kinetic_energy;
    }
    if(!rank) std::cout<<"balanced="<<balanced<<" membrane_balance="<<balance
                       <<" grid_leakage="<<leakage<<" total_defect="<<total<<" peak_flux="<<peak_flux
                       <<" flux_error="<<flux_error<<" peak_mass_change="<<peak_mass
                       <<" peak_transfer="<<peak_transfer<<'\n';
    check(balance<1e-8 && flux_error<1e-11 && peak_flux>1e-9 && peak_transfer>1e-5 &&
          peak_mass>1e-10,"Fluid or coupled membrane energy balance");
    if(balanced) check(leakage<1e-10 && total<1e-8,"Moving wall grid leakage or total mechanical energy");
}
} // namespace

int main(int argc,char** argv) {
    MPI_Init(&argc,&argv);
    int rank,status=0;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    try {
        shear(rank,0);
        shear(rank,.3);
        refinement(rank);
        translate(rank);
        uniform_and_identity();
        vortex(rank);
        membrane_balance(rank,false);
        membrane_balance(rank,true);
    }
    catch(const std::exception& e) {
        if(!rank) std::cerr<<e.what()<<'\n';
        status=1;
    }
    MPI_Finalize();
    return status;
}
