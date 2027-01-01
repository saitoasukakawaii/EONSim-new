#include "eonsim/vem_flow3d_transient2.hpp"
#include "eonsim/vem_flow3d_petsc.hpp"
#include <petscsys.h>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace eonsim::flow3d;

void expect(MPI_Comm comm,bool ok,const char* message) {
    int bad=!ok,any=0;
    if(MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS||any)
        throw std::runtime_error(message);
}

void verify_split(MPI_Comm comm,int rank,int size,PressurePC mode) {
    // Only one rank contributes local terms. Pressure IDs all belong to the
    // last process on two ranks. A repeated request crosses the partition.
    constexpr int velocity=96,n=velocity+4;
    auto stats=std::make_shared<FieldSplitStats>();
    auto session=make_petsc_fieldsplit_solver(mode,stats);
    for(int pass=0;pass<3;++pass) {
        std::vector<Entry> p;
        std::vector<int> ids;
        if(rank==size-1) {
            for(int i=0;i<n;++i) ids.push_back(i);
            ids.push_back(0);
            for(int i=0;i<velocity;++i) {
                p.push_back({i,i,3.+pass});
                if(i>0) p.push_back({i,i-1,-1.});
                if(i+1<velocity) p.push_back({i,i+1,-1.});
            }
            for(int i=velocity;i<n;++i) {
                // Overlapping pairs give the inner solve a tridiagonal
                // SELFP with an essential off-diagonal contribution.
                int j=(mode==PressurePC::jacobi?12:1)*(i-velocity);
                p.push_back({i,j,1.});
                p.push_back({j,i,1.});
                p.push_back({i,j+1,-1.});
                p.push_back({j+1,i,-1.});
            }
            // Trigger a collective COO rebuild after a same-graph refresh.
            if(pass==2) std::reverse(p.begin(),p.end());
        }
        int calls=0;
        auto apply=[&](const std::vector<double>& x) {
            ++calls;
            std::vector<Term> y;
            for(const auto& a:p) y.push_back({a.row,a.value*x.at(a.col)});
            // Omit this nonsymmetric contribution from the preconditioner.
            if(!p.empty()) y.push_back({3,(.25+pass)*x.at(n)});
            return y;
        };
        std::vector<double> exact;
        for(int id:ids) exact.push_back(1.+id*.01+pass);
        const auto b=apply(exact);
        const auto previous=stats->pressure_iterations;
        const auto u=session(comm,n,velocity,apply,p,b,ids,1e-10);
        bool ok=calls>1&&u.iterations>0&&u.residual<=1e-10&&u.values.size()==ids.size();
        ok=ok&&(mode==PressurePC::jacobi?stats->pressure_iterations==0:stats->pressure_iterations>previous);
        for(std::size_t i=0;i<ids.size();++i) ok=ok&&std::abs(u.values[i]-exact[i])<1e-8;
        expect(comm,ok,"FieldSplit shell action, halo scatter or COO refresh");
        bool rejected=false;
        if(pass==2) {
            try { session(comm,n,rank?velocity:-1,apply,p,b,ids,1e-10); }
            catch(const std::runtime_error&) { rejected=true; }
            expect(comm,rejected,"Invalid FieldSplit partition was accepted");
            rejected=false;
            const auto bad_mode=size==1?static_cast<PressurePC>(-1):
                (rank?PressurePC::gmres:PressurePC::jacobi);
            try { make_petsc_fieldsplit_solver(bad_mode)(comm,n,velocity,apply,p,b,ids,1e-10); }
            catch(const std::runtime_error&) { rejected=true; }
            expect(comm,rejected,"Inconsistent pressure mode was accepted");
        }
    }
}

void verify_vessel(MPI_Comm comm,int rank,bool outlet) {
    Problem p;
    p.mesh=tube(8,2,1,3,true);
    p.vessel=vessel(1,.15,3,1.1,2,4);
    p.dt=.04;
    p.steps=3;
    p.bdf2=true;
    p.step_sizes={.04,.032,.048};
    p.viscosity=.15;
    p.linear_tolerance=1e-11;
    p.boundary=[](Point x,double t)->Point {
        return {0,0,(1-x[0]*x[0]-x[1]*x[1])*(x[2]==0?.3*t:.1*t)};
    };
    if(outlet) {
        p.outlet=RCR{.35,1.4,.2};
        p.backflow=.5;
        p.boundary=[](Point x,double t)->Point {
            const double peak=.012*(1-std::cos(2*std::acos(-1.)*t/.32));
            return {0,0,x[2]==0?peak*(1-x[0]*x[0]-x[1]*x[1]):0.};
        };
    }
    const auto stats=std::make_shared<FieldSplitStats>();
    const auto ref=solve_quadratic_transient(comm,p,make_petsc_fieldsplit_solver());
    const auto alt=solve_quadratic_transient(comm,p,make_petsc_fieldsplit_solver(PressurePC::gmres,stats));
    expect(comm,ref.history.size()==3&&alt.history.size()==3&&stats->pressure_iterations>0&&
           ref.projections.size()==alt.projections.size(),"Missing nested pressure solve");
    int outer_jacobi=0,outer_gmres=0;
    double error=0,time=0,div=0,backflow=0;
    bool valid=true;
    auto compare=[&](const auto& a,const auto& b) {
        if(a.size()!=b.size()) { valid=false; return; }
        for(std::size_t k=0;k<a.size();++k) {
            valid=valid&&std::isfinite(a[k])&&std::isfinite(b[k]);
            error=std::max(error,std::abs(a[k]-b[k]));
        }
    };
    for(std::size_t i=0;i<alt.history.size();++i) {
        const auto& a=ref.history[i];
        const auto& b=alt.history[i];
        time+=p.step_sizes[i];
        for(const auto* h:{&a,&b}) {
            expect(comm,h->krylov_iterations>0&&h->jacobian_actions>0&&h->residual<=p.tolerance&&
                   h->divergence_l2<=p.tolerance&&std::abs(h->time-time)<1e-13&&h->bdf2==(i>0)&&
                   h->wall_strain_energy>1e-10&&h->power_defect<1e-10&&h->gcl<1e-10&&
                   std::abs(h->grid_power_defect)<1e-9,"FieldSplit BDF2 vessel diagnostics");
            div=std::max(div,h->divergence_l2);
        }
        outer_jacobi+=a.krylov_iterations;
        outer_gmres+=b.krylov_iterations;
        if(outlet) {
            for(const auto* h:{&a,&b}) {
                expect(comm,h->outlet_residual<1e-8&&h->backflow_power>=0&&
                       std::abs(h->energy_residual)<1e-8&&std::abs(h->outlet_pressure-
                       h->capacitor_pressure-p.outlet->proximal*h->outlet_flow)<1e-8,
                       "FieldSplit RCR pressure or power");
            }
            backflow=std::max(backflow,std::min(a.backflow_power,b.backflow_power));
            compare(Vector{a.outlet_flow,a.outlet_pressure,a.capacitor_pressure,a.backflow_power},
                    Vector{b.outlet_flow,b.outlet_pressure,b.capacitor_pressure,b.backflow_power});
        }
        compare(a.wall_displacement,b.wall_displacement);
        compare(a.wall_velocity,b.wall_velocity);
        compare(a.fluid_on_wall,b.fluid_on_wall);
    }
    for(std::size_t i=0;i<alt.projections.size();++i) {
        compare(ref.projections[i].velocity,alt.projections[i].velocity);
        compare(ref.projections[i].pressure,alt.projections[i].pressure);
    }
    MPI_Allreduce(MPI_IN_PLACE,&error,1,MPI_DOUBLE,MPI_MAX,comm);
    if(!rank) {
        std::cout<<"FieldSplit BDF2 vessel";
        if(outlet) std::cout<<" RCR backflow_power="<<backflow;
        std::cout<<" jacobi_outer="<<outer_jacobi<<" gmres_outer="<<outer_gmres
            <<" pressure_inner="<<stats->pressure_iterations<<" max_difference="<<error
            <<" div_L2="<<div<<std::endl;
    }
    if(outlet) expect(comm,backflow>0,"Inactive RCR reverse-flow traction");
    expect(comm,valid&&error<1e-8,"P2 vessel pressure preconditioner changed the solution");
}

void verify_ale(MPI_Comm comm,int rank) {
    Problem p;
    p.mesh=box(2,2,2);
    p.dt=.05;
    p.steps=2;
    p.motion=[](Point x,double t){x[1]+=.3*t;return x;};
    p.initial=p.boundary=[](Point x,double)->Point{return {x[1],0,0};};
    p.force=[](Point,double)->Point{return {1,-.5,.25};};
    p.linear_tolerance=1e-11;
    const auto result=solve_quadratic_transient(comm,p,make_petsc_fieldsplit_solver());
    double error=0;
    int krylov=0;
    for(const auto& h:result.history) {
        expect(comm,h.krylov_iterations>0&&h.jacobian_actions>0&&h.residual<p.tolerance&&
            h.divergence_l2<p.tolerance&&std::abs(h.grid_power_defect)<1e-10,
            "PETSc P2 translating mesh");
        krylov+=h.krylov_iterations;
    }
    for(const auto& q:result.projections) {
        const auto x=q.center;
        const double pressure=x[0]-.5-.5*(x[1]-.5-.3*p.dt*p.steps)+.25*(x[2]-.5);
        const auto u=q.velocity_at(x);
        error=std::max({error,std::abs(q.pressure_at(x)-pressure),std::hypot(u[0]-x[1],u[1],u[2])});
    }
    MPI_Allreduce(MPI_IN_PLACE,&error,1,MPI_DOUBLE,MPI_MAX,comm);
    expect(comm,error<1e-8,"FieldSplit P2 velocity or recovered pressure");
    if(!rank) std::cout<<"FieldSplit P2 ALE krylov="<<krylov<<" error="<<error<<std::endl;
}

void verify(MPI_Comm comm,int rank,int size) {
    verify_split(comm,rank,size,PressurePC::jacobi);
    verify_split(comm,rank,size,PressurePC::gmres);
    verify_ale(comm,rank);
    verify_vessel(comm,rank,false);
    verify_vessel(comm,rank,true);
    // One global row. The last rank submits the matrix and requests two
    // values. Rank zero owns the row but, for multiple ranks, requests none.
    std::vector<Entry> A;
    std::vector<Term> b;
    std::vector<int> ids;
    if(rank==size-1) {
        A={{0,0,2},{0,0,1}};
        b={{0,1},{0,5}};
        ids={0,0};
    }
    const auto small=petsc_solve(comm,1,A,b,ids,1e-12);
    expect(comm,small.values.size()==ids.size()&&small.residual<=1e-12&&
           std::all_of(small.values.begin(),small.values.end(),[](double v){return std::abs(v-2)<1e-12;}),
           "PETSc empty rank or duplicate scatter");
    if(rank==0) ids.push_back(1);
    bool rejected=false;
    try { petsc_solve(comm,1,A,b,ids,1e-12); }
    catch(const std::runtime_error&) { rejected=true; }
    expect(comm,rejected,"PETSc invalid request was not rejected collectively");

    Problem p;
    p.mesh=box(2,2,2);
    p.boundary=[](Point x,double) -> Point { return {x[1],0,0}; };
    const auto result=solve(comm,p,petsc_solve);
    expect(comm,result.history.size()==1,"Missing PETSc shear history");
    const auto& s=result.history.front();
    expect(comm,s.iterations>0&&s.krylov_iterations>0&&s.residual<=p.tolerance&&
           s.divergence_l2<=p.tolerance,"PETSc shear residual or divergence");
    int count=static_cast<int>(result.local.size()),total=0;
    MPI_Allreduce(&count,&total,1,MPI_INT,MPI_SUM,comm);
    bool ok=total==8;
    double error=0;
    for(const auto& cell:result.local) {
        ok=ok&&cell.velocity.size()==cell.positions.size()&&cell.velocity.size()==14&&
           std::abs(cell.pressure)<1e-8&&std::abs(cell.divergence)<1e-8;
        if(cell.velocity.size()!=cell.positions.size()) continue;
        for(std::size_t i=0;i<cell.velocity.size();++i) {
            const auto& u=cell.velocity[i];
            const auto e=std::hypot(u[0]-cell.positions[i][1],u[1],u[2]);
            ok=ok&&std::isfinite(e);
            error=std::max(error,e);
        }
    }
    double maximum=0;
    MPI_Allreduce(&error,&maximum,1,MPI_DOUBLE,MPI_MAX,comm);
    expect(comm,ok&&maximum<1e-8,"PETSc shear velocity, pressure or cell ownership");
    // The same shear also solves the rotational form with the gradient
    // of x^3. Check the P0 Bernoulli pressure, not the static pressure.
    p.rotational=p.pressure_robust=true;
    p.force=[](Point x,double)->Point { return {3*x[0]*x[0],0,0}; };
    const auto robust=solve(comm,p,petsc_solve);
    bool balanced=true;
    for(const auto& c:robust.local) {
        const double x=c.center[0],y=c.center[1];
        const double target=x*x*x+x/16-.25+.5*(y*y+1./48-1./3);
        balanced=balanced && std::abs(c.pressure-target)<1e-8 &&
                 std::hypot(c.mean_velocity[0]-y,c.mean_velocity[1],c.mean_velocity[2])<1e-8;
    }
    expect(comm,balanced && std::abs(robust.history[0].convective_power)<1e-12,
           "PETSc reconstructed rotational shear");
    p.initial=p.boundary;
    p.motion=[](Point x,double t) { x[1]+=.4*t; return x; };
    p.dt=.05;
    p.steps=2;
    p.energy_balanced_ale=true;
    const auto moving=solve(comm,p,petsc_solve);
    bool translated=moving.history.size()==2;
    for(const auto& h:moving.history)
        translated=translated && h.krylov_iterations>0 && h.divergence_l2<=p.tolerance &&
                   std::abs(h.grid_power_defect)<1e-10 && std::abs(h.energy_residual)<1e-8;
    for(const auto& c:moving.local) {
        const double x=c.center[0];
        translated=translated && std::abs(c.static_pressure-(x*x*x+x/16-.25))<1e-8;
        for(std::size_t i=0;i<c.velocity.size();++i) {
            const auto& u=c.velocity[i];
            translated=translated && std::hypot(u[0]-c.positions[i][1],u[1],u[2])<1e-8;
        }
    }
    expect(comm,translated,"PETSc balanced translation or static pressure recovery");
    if(!rank) std::cout<<"PETSc VEM shear ranks="<<size<<" max_error="<<maximum
                       <<" residual="<<s.residual<<" div="<<s.divergence_l2<<'\n';
}
} // namespace

int main(int argc,char** argv) {
    if(PetscInitialize(&argc,&argv,nullptr,nullptr)) return 1;
    int rank=0,size=1,status=0;
    MPI_Comm_rank(PETSC_COMM_WORLD,&rank);
    MPI_Comm_size(PETSC_COMM_WORLD,&size);
    try { verify(PETSC_COMM_WORLD,rank,size); }
    catch(const std::exception& e) {
        if(!rank) std::cerr<<e.what()<<'\n';
        status=1;
    }
    if(PetscFinalize()) status=1;
    return status;
}
