#include "eonsim/vem_flow3d_transient2.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <map>
#include "eonsim/vem_flow3d_quadratic.hpp"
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
template<bool outlet=false>
Update columns(MPI_Comm comm,int n,int primal,const Action& op,const std::vector<Entry>& pc,
               const std::vector<Term>& rhs,const Face& ids,double tolerance) {
    check(n-primal==2+int(outlet)&&primal>48&&n<160,"Unexpected P2 vessel field layout");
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
        ok=ok&&(i<primal?aux[i*n+i]>0:(outlet&&i==n-1?aux[i*n+i]<0:aux[i*n+i]==0));
        for(int j=0;j<n;++j) {
            symmetry=std::max(symmetry,std::abs(aux[i*n+j]-aux[j*n+i]));
            diff=std::max(diff,std::abs(aux[i*n+j]-full[i*n+j]));
            if(j>=primal) {
                ok=ok&&std::abs(full[i*n+j]-aux[i*n+j])<1e-11;
                if(i>=primal-48&&i<primal) wall=std::max(wall,std::abs(aux[i*n+j]));
            }
        }
    }
    if(outlet) {
        // Only the eight radial midpoint z-components of the octagon
        // contribute. Each integrates to 2/3 of one fan triangle's area.
        int count=0;
        for(int i=0;i<n-1;++i) {
            const double weight=aux[(n-1)*n+i];
            if(std::abs(weight)<1e-12) continue;
            ++count;
            ok=ok&&i<primal-48&&std::abs(weight-std::sqrt(2.)/6)<1e-11;
        }
        check(ok&&count==8,"Incorrect RCR trace weights, sign or pressure diagonal");
    }
    check(ok&&symmetry<1e-10&&wall>1e-5&&diff>1e-7,"P2 block preconditioner or pressure coupling");
    return distributed_solve(comm,n,jac,rhs,ids,tolerance);
}
void verify(int rank,bool sectors,bool variable=false) {
    auto p=pulse(sectors);
    if(variable) {
        p.bdf2=true;
        p.step_sizes={.04,.032,.048};
        p.steps=int(p.step_sizes.size());
    }
    const auto& w=*p.vessel;
    const auto r=solve_quadratic_transient(MPI_COMM_WORLD,p);
    Vector d(w.size),v(w.size),dm(d),vm(v);
    double prior=0,older_energy=0,kinematics=0;
    int step=0;
    check(int(r.history.size())==p.steps,"Missing P2 vessel steps");
    double div=0,force=0,balance=0,work=0,grid=0,energy=0,trace=0,pressure=0;
    int krylov=0;
    for(const auto& h:r.history) {
        const double dt=variable?p.step_sizes[step]:p.dt;
        const double ratio=variable&&step?dt/prior:0;
        check(h.step_size==dt&&h.bdf2==(ratio>0)&&
              (!h.bdf2||(h.be_dissipation==0&&h.wall_be_dissipation==0)),
              "Wrong vessel startup or BDF2 diagnostics");
        // Independently differentiate the returned states, without the
        // implementation's q and b or its reconstructed displacement.
        auto rate=[&](double a,double b,double c) {
            return ((1+2*ratio)*a/(1+ratio)-(1+ratio)*b+ratio*ratio*c/(1+ratio))/dt;
        };
        Vector dv(w.size);
        for(int i=0;i<w.size;++i) {
            const double speed=rate(h.wall_displacement[i],d[i],dm[i]);
            kinematics=std::max(kinematics,std::abs(speed-h.wall_velocity[i]));
            dv[i]=rate(h.wall_velocity[i],v[i],vm[i]);
        }
        dm=d;
        vm=v;
        d=h.wall_displacement;
        v=h.wall_velocity;
        const auto f=w.force(d),inertia=w.mass(dv);
        for(int i=0;i<w.size;++i) {
            force=std::max(force,std::abs(f[i]+inertia[i]-h.fluid_on_wall[i]));
            if(i>=24) force=std::max(force,std::abs(h.fluid_on_wall[i]));
        }
        const double next=h.kinetic_energy+w.energy(d)+.5*dot(v,w.mass(v));
        // Remove the mesh part of convection and close the balance with
        // the independently integrated boundary sweep, not mass_change_power.
        const double power=rate(next,energy,older_energy);
        check(std::abs(power-h.energy_rate)<1e-10,"P2 vessel energy derivative");
        balance=std::max(balance,std::abs(power+h.viscous_dissipation+
            h.fluid_time_remainder+h.wall_time_remainder+h.convective_power-h.mesh_power-
            h.mesh_boundary_power-h.prescribed_power));
        older_energy=energy;
        energy=next;
        prior=dt;
        ++step;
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
        // Reconstruct the reference fan and check every constrained P2
        // sample, including center-to-corner and perimeter midpoints.
        std::vector<Point> ref;
        std::map<int,int> vertex;
        for(int id:c.ids) {
            if(std::size_t(id)>=p.mesh.vertices.size()) break;
            vertex[id]=int(ref.size());
            ref.push_back(p.mesh.vertices[id]);
        }
        auto faces=p.mesh.cells[c.id];
        for(auto& face:faces) for(int& j:face) j=vertex.at(j);
        const auto q=quadratic(element(ref,faces));
        std::map<std::pair<int,int>,int> mid;
        int index=int(q.nodes.size()-q.edges.size());
        for(auto [j,k]:q.edges) mid[{j,k}]=index++;
        auto test=[&](int node,int axis,double velocity,double delta) {
            trace=std::max({trace,std::abs(c.velocity.at(node)[axis]-velocity),
                            std::abs(c.positions.at(node)[axis]-q.nodes[node][axis]-delta)});
        };
        for(std::size_t j=0;j<faces.size();++j) {
            const auto& face=faces[j];
            if(std::any_of(face.begin(),face.end(),[&](int k) {
                return std::hypot(ref[k][0],ref[k][1])<.99;
            })) continue;
            // The unsplit prism also has a cross-section with all its
            // vertices on the lumen. Only lateral faces change height.
            if(std::all_of(face.begin(),face.end(),[&](int k) {
                return ref[k][2]==ref[face[0]][2];
            })) continue;
            const int center=int(ref.size()+j);
            for(int axis=0;axis<3;++axis) {
                Vector mean(w.size);
                for(int k:face) {
                    const auto a=w.trace(ref[k],axis);
                    for(int z=0;z<w.size;++z) mean[z]+=a[z]/face.size();
                }
                test(center,axis,dot(mean,v),dot(mean,d));
                int prev=face.back();
                for(int k:face) {
                    const auto a=w.trace(ref[k],axis),b=w.trace(ref[prev],axis);
                    test(k,axis,dot(a,v),dot(a,d));
                    test(mid.at(std::minmax(prev,k)),axis,.5*(dot(a,v)+dot(b,v)),.5*(dot(a,d)+dot(b,d)));
                    test(mid.at({k,center}),axis,.5*(dot(a,v)+dot(mean,v)),.5*(dot(a,d)+dot(mean,d)));
                    prev=k;
                }
            }
        }
    }
    trace=maximum(trace);
    pressure=maximum(pressure);
    if(!rank) std::cout<<"P2 vessel cells="<<p.mesh.cells.size()<<" krylov="<<krylov
        <<" div_L2="<<div<<" trace="<<trace<<" force="<<force<<" grid="<<grid<<" work="<<work
        <<" bdf2="<<variable<<" kinematics="<<kinematics<<" energy="<<balance<<" pressure_modes="<<pressure<<std::endl;
    check(kinematics<1e-11&&div<p.tolerance&&trace<1e-11&&force<1e-8&&grid<1e-10&&balance<1e-8&&
          work>1e-6&&pressure>1e-6,"P2 FSI continuity, kinematics or mechanical balance");
    if(!sectors) {
        const auto ref=solve_quadratic_transient(MPI_COMM_WORLD,p,columns<>);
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
double amplitude(double t) {
    return .012*(1-std::cos(2*std::acos(-1.)*t/.32));
}

// Integrate the current wall velocity, not a finite difference of cell
// volumes. On each lateral fan triangle the wall trace is affine.
double wall_flux(const Problem& p,const Step& h) {
    auto x=p.mesh.vertices;
    std::vector<Point> v(x.size());
    for(std::size_t i=0;i<x.size();++i) for(int d=0;d<3;++d) {
        const auto a=p.vessel->trace(p.mesh.vertices[i],d);
        x[i][d]+=dot(a,h.wall_displacement);
        v[i][d]=dot(a,h.wall_velocity);
    }
    double flux=0;
    // tube() stores the two end faces first, then outward side loops.
    for(const auto& cell:p.mesh.cells) for(std::size_t k=2;k<cell.size();++k) {
        const auto& face=cell[k];
        Point center{},speed{};
        for(int i:face) for(int d=0;d<3;++d) {
            center[d]+=x[i][d]/face.size();
            speed[d]+=v[i][d]/face.size();
        }
        int j=face.back();
        for(int i:face) {
            for(int d=0;d<3;++d) {
                const int a=(d+1)%3,b=(d+2)%3;
                const double area=(x[j][a]-center[a])*(x[i][b]-center[b])-
                                  (x[j][b]-center[b])*(x[i][a]-center[a]);
                flux+=area*(v[i][d]+v[j][d]+speed[d])/6;
            }
            j=i;
        }
    }
    return flux;
}

void verify_outlet(int rank,bool elastic) {
    auto p=pulse(false);
    if(!elastic) p.vessel.reset();
    p.outlet=RCR{.35,1.4,.2,.001,.002};
    p.boundary=[](Point x,double t)->Point {
        // Clamp the polygon rim, including the edge midpoints.
        const double r2=x[0]*x[0]+x[1]*x[1];
        return {0,0,x[2]==0&&r2<.81?amplitude(t)*(1-r2):0.};
    };
    p.bdf2=true;
    p.steps=elastic?3:16; // two complete inlet cycles in the fixed tube
    for(int i=0;i<p.steps;++i) p.step_sizes.push_back(i%2?.05:.03);
    const auto result=solve_quadratic_transient(MPI_COMM_WORLD,p);
    check(int(result.history.size())==p.steps,"Incomplete RCR trajectory");
    const RCR m=*p.outlet;
    double old=m.initial,older=old,mass=0,law=0,power=0,peak=0,motion=0;
    Vector d(48),dm(48);
    for(int i=0;i<p.steps;++i) {
        const auto& h=result.history[i];
        const double dt=p.step_sizes[i],ratio=i?dt/p.step_sizes[i-1]:0.;
        auto rate=[&](double a,double b,double c) {
            return ((1+2*ratio)*a-(1+ratio)*(1+ratio)*b+ratio*ratio*c)/((1+ratio)*dt);
        };
        const double q=h.outlet_flow,s=h.capacitor_pressure;
        // Inlet radial midpoint samples are 3/4 of the peak. P2 triangle
        // quadrature averages the three edge midpoints (3/4,3/4,0).
        const double wall=elastic?wall_flux(p,h):0.;
        mass=std::max(mass,std::abs(q+wall-std::sqrt(2.)*amplitude(h.time)));
        motion=std::max(motion,std::abs(wall));
        peak=std::max(peak,std::abs(q));
        law=std::max({law,std::abs(m.compliance*rate(s,old,older)+s/m.distal-q),
                      std::abs(h.outlet_pressure-m.reference-m.proximal*q-s)});
        const double energy=.5*m.compliance*s*s;
        const double storage=.5*m.compliance*rate(s*s,old*old,older*older);
        const double loss=m.proximal*q*q+s*s/m.distal;
        const double delivered=m.reference*q+storage+loss+h.outlet_time_remainder;
        const double balance=h.energy_rate+h.fluid_time_remainder+h.wall_time_remainder+
            h.viscous_dissipation+h.convective_power-h.mesh_power-h.mesh_boundary_power+
            delivered-h.prescribed_power;
        power=std::max({power,std::abs(h.outlet_power-delivered),std::abs(balance)});
        check(h.bdf2==(i>0)&&h.step_size==dt&&h.residual<=p.tolerance&&
              h.divergence_l2<=p.tolerance&&h.outlet_residual>=0&&h.outlet_residual<1e-8&&
              h.gcl<1e-11&&h.power_defect<1e-11&&std::abs(h.energy_residual)<1e-8&&
              std::abs(h.outlet_energy-energy)<1e-12&&std::abs(h.outlet_energy_rate-storage)<1e-12&&
              std::abs(h.outlet_loss-loss)<1e-12&&std::abs(h.outlet_power-q*h.outlet_pressure)<1e-10,
              "Invalid RCR state or work");
        if(elastic) {
            double kinematics=0;
            for(int j=0;j<48;++j) kinematics=std::max(kinematics,
                std::abs(rate(h.wall_displacement.at(j),d[j],dm[j])-h.wall_velocity.at(j)));
            check(kinematics<1e-11&&h.wall_strain_energy>0,"Missing RCR wall response");
            dm=d;
            d=h.wall_displacement;
        }
        older=old;
        old=s;
    }
    if(!rank) std::cout<<"RCR elastic="<<elastic<<" steps="<<p.steps<<" peak="<<peak
        <<" mass="<<mass<<" wall_flux="<<motion<<" law="<<law<<" power="<<power<<std::endl;
    check(peak>1e-6&&law<1e-8&&power<1e-8&&mass<1e-8&&(!elastic||motion>1e-6),
          "RCR flow, capacitor history or energy balance");
    if(elastic) {
        const auto ref=solve_quadratic_transient(MPI_COMM_WORLD,p,columns<true>);
        p.outlet->proximal*=4;
        const auto loaded=solve_quadratic_transient(MPI_COMM_WORLD,p);
        double error=0,response=0;
        for(int i=0;i<p.steps;++i) {
            const auto& h=result.history[i];
            const auto& a=ref.history[i];
            error=std::max({error,std::abs(h.outlet_pressure-a.outlet_pressure),
                            std::abs(h.outlet_flow-a.outlet_flow)});
            for(int j=0;j<48;++j) {
                error=std::max(error,std::abs(h.wall_velocity[j]-a.wall_velocity[j]));
                response=std::max(response,std::abs(h.wall_velocity[j]-loaded.history[i].wall_velocity[j]));
            }
        }
        if(!rank) std::cout<<"RCR assembled difference="<<error<<" wall response="<<response<<std::endl;
        check(error<1e-7&&response>1e-7,"RCR shell or pressure feedback");
    } else {
        // With no inflow and a discharged capacitor, all cell pressures
        // must equal the absolute reference pressure. No mean gauge remains.
        p.boundary={};
        p.outlet->initial=0;
        p.step_sizes.clear();
        p.steps=1;
        const auto rest=solve_quadratic_transient(MPI_COMM_WORLD,p);
        double error=0;
        for(const auto& c:rest.local) error=std::max(error,std::abs(c.pressure-m.reference));
        check(maximum(error)<1e-8&&std::abs(rest.history.front().outlet_flow)<1e-10,
              "Wrong pressure reference at rest");
        p.outlet->compliance=0;
        bool rejected=false;
        try {solve_quadratic_transient(MPI_COMM_WORLD,p);}
        catch(const std::exception&) {rejected=true;}
        check(rejected,"Invalid RCR compliance accepted");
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
        verify(rank,false,true);
        verify(rank,true,true);
        verify_outlet(rank,false);
        verify_outlet(rank,true);
    } catch(const std::exception& e) {
        if(!rank) std::cerr<<e.what()<<'\n';
        status=1;
    }
    MPI_Finalize();
    return status;
}
