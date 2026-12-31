#include "eonsim/vem_flow3d_transient2.hpp"
#include "eonsim/vem_flow3d_port.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace {
using namespace eonsim::flow3d;

void check(bool ok,const char* why) {
    int failed=!ok;
    MPI_Allreduce(MPI_IN_PLACE,&failed,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    if(failed) throw std::runtime_error(why);
}

Problem problem() {
    Problem p;
    p.bdf2=true;
    p.density=.5;
    p.viscosity=.2;
    p.linear_tolerance=1e-11;
    p.mesh=box(2,2,2);
    for(auto& x:p.mesh.vertices) if(x==Point{.5,.5,.5}) x={.57,.45,.54};
    return p;
}

void history(const Problem& p,const QuadraticResult& r) {
    check(int(r.history.size())==p.steps&&r.local.size()==r.projections.size(),"BDF2 result layout");
    double time=0;
    for(int i=0;i<p.steps;++i) {
        const double dt=p.step_sizes.empty()?p.dt:p.step_sizes[i];
        time+=dt;
        const auto& h=r.history[i];
        check(std::abs(h.time-time)<1e-13&&h.step_size==dt&&h.bdf2==(i>0)&&
              (h.bdf2?h.be_dissipation==0:h.be_dissipation==h.fluid_time_remainder)&&
              h.residual<=p.tolerance&&
              h.divergence_l2<=p.tolerance&&h.gcl<1e-11&&std::abs(h.grid_power_defect)<1e-10&&
              std::abs(h.energy_residual)<1e-8,"BDF2 startup, accepted time, divergence or power");
    }
}

void stretch(int rank,bool shear) {
    auto p=problem();
    p.step_sizes={.025,.05,.03,.045,.02};
    p.steps=int(p.step_sizes.size());
    // Transverse shear on an axially stretched warped box has zero (w.grad)u.
    // Add a varying pressure gradient so the linear solve remains active.
    p.initial=p.boundary=[shear](Point x,double)->Point {
        return shear?Point{x[1],0,0}:Point{.125,-.25,.5};
    };
    if(shear) p.force=[](Point,double t)->Point{return {1+t,.4*(1+t),.2*(1+t)};};
    p.motion=[shear](Point x,double t) {
        if(!shear&&x[0]==.57) x[1]+=.2*std::sin(3*t);
        x[2]*=1+.3*t+.7*t*t;
        return x;
    };
    const auto r=solve_quadratic_transient(MPI_COMM_WORLD,p);
    history(p,r);
    double error=0;
    for(const auto& h:r.history) {
        // The swept volume rate is exact on a quadratic after BE startup.
        const double t=h.time,V=1+.3*t+.7*t*t,rate=.3+(h.bdf2?1.4:.7)*t;
        const double e=shear?p.density/6:.5*p.density*21./64.;
        check(std::abs(h.volume-V)<1e-11&&std::abs(h.kinetic_energy-e*V)<1e-10&&
              std::abs(h.mesh_boundary_power-e*rate)<1e-10&&std::abs(h.mass_change_power-e*rate)<1e-10&&
              std::abs(h.energy_rate-e*rate)<1e-10&&std::abs(h.mesh_power)<1e-10&&
              (!shear||(h.krylov_iterations>0&&std::abs(h.viscous_dissipation-p.viscosity*V)<1e-10)),
              "BDF2 swept history, energy rate or shear work");
    }
    const double t=r.history.back().time,V=r.history.back().volume;
    for(std::size_t k=0;k<r.local.size();++k) {
        const auto& c=r.local[k];
        for(std::size_t i=0;i<c.positions.size();++i) {
            const auto x=c.positions[i],v=p.boundary(x,t),u=c.velocity[i];
            const double pressure=shear?(1+t)*(x[0]-.5+.4*(x[1]-.5)+.2*(x[2]-.5*V)):0.;
            error=std::max({error,std::hypot(u[0]-v[0],u[1]-v[1],u[2]-v[2]),
                            std::abs(r.projections[k].pressure_at(x)-pressure)});
        }
    }
    MPI_Allreduce(MPI_IN_PLACE,&error,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
    check(error<1e-8,"BDF2 stretched mesh velocity or pressure changed");
    if(!rank) std::cout<<"BDF2 stretch shear="<<shear<<" error="<<error<<std::endl;
}

void refine(int rank) {
    auto p=problem();
    constexpr double end=.24;
    // At fixed X=x-.4t the exact velocity is cubic in time. Its spatial
    // trace is P2, allowing the time error to be isolated at fixed resolution.
    p.motion=[](Point x,double t){x[0]+=.4*t;return x;};
    p.initial=p.boundary=[](Point x,double t)->Point {
        const double a=1+t*t*t,X=x[0]-.4*t;
        return {a*x[1]*x[1],a*x[2]*x[2],a*X*X};
    };
    p.force=[rho=p.density,mu=p.viscosity](Point x,double t)->Point {
        const double a=1+t*t*t,b=3*t*t,X=x[0]-.4*t,y=x[1],z=x[2];
        return {rho*(b*y*y+2*a*a*y*z*z)+a*(1-2*mu),
                rho*(b*z*z+2*a*a*z*X*X)+a*(-2-2*mu),
                rho*(b*X*X+2*a*X*(a*y*y-.4))+a*(.3-2*mu)};
    };
    double previous[2]{};
    for(int steps:{4,8,16}) {
        p.steps=steps;
        p.step_sizes.resize(steps);
        for(int i=0;i<steps;++i) p.step_sizes[i]=(i%2?1.25:.75)*end/steps;
        const auto r=solve_quadratic_transient(MPI_COMM_WORLD,p);
        history(p,r);
        double error[2]{};
        for(std::size_t k=0;k<r.local.size();++k) {
            const auto& c=r.local[k];
            const auto& q=r.projections[k];
            for(std::size_t i=0;i<c.positions.size();++i) {
                const auto x=c.positions[i],u=p.boundary(x,end);
                const double pressure=(1+end*end*end)*(x[0]-.4*end-.5-2*(x[1]-.5)+.3*(x[2]-.5));
                for(int d=0;d<3;++d) error[0]=std::max(error[0],std::abs(c.velocity[i][d]-u[d]));
                error[1]=std::max(error[1],std::abs(q.pressure_at(x)-pressure));
            }
        }
        MPI_Allreduce(MPI_IN_PLACE,error,2,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
        if(!rank) std::cout<<"BDF2 steps="<<steps<<" trace_error="<<error[0]
                           <<" pressure_error="<<error[1]<<std::endl;
        for(int k=0;k<2;++k) {
            check(error[k]>0&&std::isfinite(error[k]),"Degenerate BDF2 refinement test");
            if(steps>4) check(previous[k]>3.2*error[k]&&previous[k]<4.8*error[k],
                              "Expected second-order BDF2 convergence");
            previous[k]=error[k];
        }
    }
}

// No exact FSI solution is assumed. Compare states at one physical time
// on successive 3:5 time grids, keeping the two polyhedra and wall fixed.
void refine_vessel(int rank) {
    Problem p;
    p.mesh=tube(8,2,1,3,false);
    p.vessel=vessel(1,.15,3,1.1,2,4);
    p.viscosity=.15;
    p.bdf2=true;
    p.tolerance=1e-10;
    p.linear_tolerance=1e-12;
    constexpr double end=.16;
    p.boundary=[](Point x,double t)->Point {
        return {0,0,(1-x[0]*x[0]-x[1]*x[1])*(x[2]==0?.3:.1)*t*t*t/(end*end)};
    };
    std::array<Vector,4> old;
    std::array<double,4> previous{};
    for(int n:{4,8,16,32}) {
        p.steps=n;
        p.step_sizes.resize(n);
        for(int i=0;i<n;++i) p.step_sizes[i]=(i%2?1.25:.75)*end/n;
        const auto r=solve_quadratic_transient(MPI_COMM_WORLD,p);
        history(p,r);
        const auto& h=r.history.back();
        std::array<Vector,4> now{h.wall_displacement,h.wall_velocity,{},{}};
        for(const auto& a:r.projections) {
            now[2].insert(now[2].end(),a.velocity.begin(),a.velocity.end());
            now[3].insert(now[3].end(),a.pressure.begin(),a.pressure.end());
        }
        if(n>4) {
            std::array<double,4> diff{};
            for(int j=0;j<4;++j) {
                check(now[j].size()==old[j].size(),"Changed vessel layout during time refinement");
                for(std::size_t i=0;i<old[j].size();++i)
                    diff[j]=std::max(diff[j],std::abs(old[j][i]-now[j][i]));
            }
            MPI_Allreduce(MPI_IN_PLACE,diff.data(),4,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
            if(!rank) std::cout<<"BDF2 vessel steps="<<n<<" delta_d="<<diff[0]
                <<" delta_v="<<diff[1]<<" delta_u="<<diff[2]<<" delta_p="<<diff[3]<<std::endl;
            for(int j=0;j<4;++j) {
                check(diff[j]>0&&std::isfinite(diff[j]),"Missing vessel response during refinement");
                if(n>=16) check(previous[j]>(n==16?2.8:3.2)*diff[j]&&previous[j]<5*diff[j],
                                "Unexpected BDF2 vessel self-convergence rate");
            }
            previous=diff;
        }
        old=std::move(now);
    }
}

// On the [0,2] x [0,1] outlet, test the physical trace including the rim.
void backflow(const Quadratic& q,const std::vector<Face>& faces,const std::vector<Point>& ref,
              const Vector& flux) {
    const detail::Backflow op(q,faces,ref,1.);
    Vector u(q.nv),du(q.nv);
    auto work=[&]() {
        const auto r=op.apply(u);
        return std::inner_product(r.begin(),r.end(),u.begin(),0.);
    };
    for(int sign:{-1,0,1}) {
        const Point v{.5,1.,2.*sign};
        for(std::size_t i=0;i<q.nodes.size();++i)
            for(int d=0;d<3;++d) u[3*i+d]=v[d];
        const auto r=op.apply(u);
        double err=0;
        for(std::size_t i=0;i<q.nv;++i) {
            const double exact=sign<0?2*flux[3*(i/3)+2]*v[i%3]:0.;
            err=std::max(err,std::abs(r[i]-exact));
        }
        check(err<1e-12,"Uniform reverse, tangent or forward flow traction");
        if(!sign) {
            for(std::size_t i=0;i<q.nodes.size();++i) du[3*i+2]=-1;
            check(op.apply(u,&du)==Vector(q.nv),"Inactive derivative at zero normal velocity");
        }
    }
    for(std::size_t i=0;i<q.nodes.size();++i) {
        const auto& a=q.nodes[i];
        u[3*i]=a[0]*a[0];
        u[3*i+1]=a[0]*a[1];
        u[3*i+2]=-1-a[1]*a[1];
    }
    // Integral (1+y^2) [x^4+x^2 y^2+(1+y^2)^2].
    const double exact=(32./5)*(4./3)+(8./3)*(1./3+1./5)+2*(2+3./5+1./7);
    check(std::abs(work()-exact)<1e-12,"Degree-six backflow work");
    for(std::size_t i=0;i<q.nodes.size();++i) {
        u[3*i]=1;
        u[3*i+1]=0;
        u[3*i+2]=q.nodes[i][1]-.5*q.nodes[i][0];
    }
    // The zero contour follows the fan diagonal. On y<x/2 the integral
    // of (x/2-y) + (x/2-y)^3 is exactly 1/3+1/10.
    check(std::abs(work()-13./30)<1e-12,"Partially reversed outlet work");
    Vector plus=u,minus=u;
    constexpr double eps=1e-6;
    for(std::size_t i=0;i<q.nv;++i) {
        du[i]=std::sin(.43*i);
        plus[i]+=eps*du[i];
        minus[i]-=eps*du[i];
    }
    const auto a=op.apply(plus),b=op.apply(minus),j=op.apply(u,&du);
    double err=0;
    for(std::size_t i=0;i<q.nv;++i)
        err=std::max(err,std::abs(j[i]-(a[i]-b[i])/(2*eps)));
    check(err<1e-9,"Switched backflow tangent");
    for(std::size_t i=0;i<q.nv;++i) u[i]=std::cos(.59*i);
    check(work()>0,"Nonpositive reverse-flow dissipation");
}

void port_trace() {
    const auto mesh=box(2,2,1);
    auto t=detail::topology(mesh);
    const auto before=t;
    const auto cap=detail::open_outlet(mesh,t,1.);
    int free=0,rim=0;
    bool ok=true;
    for(std::size_t j=0;j<cap.size();++j) {
        if(!cap[j]) ok=ok&&t.base[j]==before.base[j];
        else if(t.base[j]<0) ++rim;
        else {
            ok=ok&&before.base[j]<0&&t.base[j]==before.pressures+3*free;
            ++free;
        }
    }
    // A 2x2 cap has 8 rim vertices, 8 rim midpoints, one interior
    // vertex, 4 internal edge nodes, 4 centers and 16 fan midpoints.
    check(ok&&rim==16&&free==25&&t.pressures==before.pressures+75,"P2 outlet numbering");
    for(double z:{0.,.5,1.,2.}) {
        bool rejected=false;
        try { detail::open_outlet(mesh,t,z); }
        catch(const std::runtime_error&) {rejected=true;}
        check(rejected,"Invalid or repeated P2 outlet accepted");
    }

    // Normal P2 trace integrated on [0,2] x [0,1], in either face winding.
    // The rim contributes to flux. Interior moments must have zero weight.
    const std::vector<Point> x{{0,0,0},{2,0,0},{2,1,0},{0,1,0},
                               {0,0,1},{2,0,1},{2,1,1},{0,1,1}};
    std::vector<Face> f{{0,1,2,3},{4,5,6,7},{0,1,5,4},{1,2,6,5},{2,3,7,6},{3,0,4,7}};
    for(int pass=0;pass<2;++pass) {
        const auto q=quadratic(element(x,f));
        const auto g=detail::outlet_flux(q,f,x,1.);
        const auto off=detail::outlet_flux(q,f,x,2.);
        double area=0,flux=0;
        ok=g.size()==q.nv&&std::all_of(off.begin(),off.end(),[](double a){return a==0;});
        for(std::size_t i=0;i<q.nv;++i) {
            if(i%3!=2||i/3<x.size()+f.size()||i/3>=q.nodes.size()||q.nodes[i/3][2]!=1)
                ok=ok&&g[i]==0;
            else {
                const auto& y=q.nodes[i/3];
                area+=g[i];
                flux+=g[i]*(y[0]*y[0]+y[0]*y[1]+y[1]*y[1]);
            }
        }
        check(ok&&std::abs(area-2)<1e-13&&std::abs(flux-13./3)<1e-13,"P2 cap flux moments");
        backflow(q,f,x,g);
        std::reverse(f[1].begin(),f[1].end());
    }
}

// Accelerating uniform flow on a unit box. Tangential wall velocity
// prescribes a nonzero lift even on the outlet rim. With zero body force,
// p(z) = p_out + rho * acceleration * (1-z), including its absolute level.
void outlet_patch(int rank) {
    auto p=problem();
    constexpr double acceleration=.15;
    p.outlet=RCR{.8,1.7,.25,.03,.01};
    p.backflow=.5;
    p.step_sizes={.03,.06,.025,.04};
    p.steps=int(p.step_sizes.size());
    p.boundary=[](Point,double t)->Point{return {0,0,acceleration*t};};
    const auto result=solve_quadratic_transient(MPI_COMM_WORLD,p);
    history(p,result);
    const auto& m=*p.outlet;
    double older=m.initial,old=older,error=0;
    for(int i=0;i<p.steps;++i) {
        const auto& h=result.history[i];
        const double dt=p.step_sizes[i],r=i?dt/p.step_sizes[i-1]:0;
        const double q=acceleration*h.time;
        const double cap=(q+m.compliance*((1+r)*old-r*r*older/(1+r))/dt)/
                         (1/m.distal+m.compliance*(1+2*r)/((1+r)*dt));
        const double pressure=m.reference+m.proximal*q+cap;
        error=std::max({error,std::abs(h.outlet_flow-q),std::abs(h.outlet_pressure-pressure),
                        std::abs(h.capacitor_pressure-cap),std::abs(h.backflow_power)});
        older=old;
        old=cap;
    }
    const double speed=acceleration*result.history.back().time;
    for(std::size_t k=0;k<result.local.size();++k) {
        const auto& cell=result.local[k];
        for(std::size_t j=0;j<cell.positions.size();++j) {
            const auto x=cell.positions[j],u=cell.velocity[j];
            const double pressure=m.reference+m.proximal*speed+old+p.density*acceleration*(1-x[2]);
            error=std::max({error,std::hypot(u[0],u[1],u[2]-speed),
                            std::abs(result.projections[k].pressure_at(x)-pressure)});
        }
    }
    MPI_Allreduce(MPI_IN_PLACE,&error,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
    if(!rank) std::cout<<"RCR acceleration trace and pressure error="<<error<<std::endl;
    check(error<1e-8,"P2 open boundary lost absolute pressure or prescribed rim flux");
}

void diameter_branch() {
    // Both diagonals of a square are active. Stretching its right edge
    // by 1e-7 at one corner leaves only one active pair, despite a gap
    // smaller than the coordinate probe step.
    std::vector<Point> x{{0,0,0},{1,0,0},{1,1,0},{0,1,0}};
    const auto tied=detail::diameter_gradient(x);
    const double scale=.5/std::sqrt(2.);
    for(int i=0;i<4;++i) for(int d=0;d<3;++d) {
        const double target=d==2?0:(x[i][d]?scale:-scale);
        check(std::abs(tied[3*i+d]-target)<1e-14,"Asymmetric diameter derivative");
    }
    x[2][0]+=1e-7;
    const auto g=detail::diameter_gradient(x);
    const double h=std::hypot(x[2][0],x[2][1]);
    for(int d=0;d<3;++d)
        check(g[3+d]==0&&g[9+d]==0&&g[d]==-g[6+d]&&std::abs(g[6+d]-x[2][d]/h)<1e-14,
              "P2 diameter derivative changed branch");
}

void schedules(int rank) {
    auto p=problem();
    p.steps=2;
    p.dt=.02;
    history(p,solve_quadratic_transient(MPI_COMM_WORLD,p));
    p.dt=0;
    auto reject=[&](const Vector& sizes) {
        p.step_sizes=sizes;
        bool rejected=false;
        try {solve_quadratic_transient(MPI_COMM_WORLD,p);}
        catch(const std::exception&) {rejected=true;}
        check(rejected,"Invalid BDF2 step schedule accepted");
    };
    reject({.02});
    reject({.02,0});
    reject({.02,-.01});
    reject({.02,.041});
    reject({.02,1e-25});
    reject({.02,std::numeric_limits<double>::quiet_NaN()});
    int ranks=1;
    MPI_Comm_size(MPI_COMM_WORLD,&ranks);
    if(ranks>1) {
        // Each rank has valid data locally, yet the global grids differ.
        reject({.02,rank?.02:.03});
        p.bdf2=rank==0;
        reject({.02,.03});
    }
}
} // namespace

int main(int argc,char** argv) {
    MPI_Init(&argc,&argv);
    int rank=0,status=0;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    try {
        port_trace();
        diameter_branch();
        schedules(rank);
        outlet_patch(rank);
        stretch(rank,false);
        stretch(rank,true);
        refine(rank);
        refine_vessel(rank);
    } catch(const std::exception& e) {
        if(!rank) std::cerr<<e.what()<<'\n';
        status=1;
    }
    MPI_Finalize();
    return status;
}
