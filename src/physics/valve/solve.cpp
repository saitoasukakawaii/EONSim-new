#include "eonsim/valve/solve.hpp"
#include "eonsim/valve/shell.hpp"
#include "parallel.hpp"
#include "eonsim/fsi_element.hpp"
#include "eonsim/solid_element.hpp"
#include "eonsim/time_step.hpp"
#include "eonsim/time_integration.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <utility>
#include <stdexcept>

// LP64 LAPACK, provided by the project's BLAS/LAPACK selection.
extern "C" void dgesv_(const int*,const int*,double*,const int*,int*,double*,const int*,int*);

namespace eonsim::valve {
namespace {
using Values=std::vector<double>;
constexpr double pi=3.14159265358979323846;
double mag(const Vec& a) {return std::hypot(a[0],a[1],a[2]);}
double maxnorm(const Values& a) {
    double n=0.;
    for(double z:a) {
        if(!std::isfinite(z)) throw StepRejected("valve: nonfinite nonlinear system");
        n=std::max(n,std::abs(z));
    }
    return n;
}

// The same virtual-work map is used on rows and columns. A commissural
// anchor may restrict to two wall nodes, all other slots have at most one.
struct Slot {
    int a=-1,b=-1;
    double f=0;
    double value(const Values& y) const {
        return (a<0?0.:(1.-f)*y[a])+(b<0?0.:f*y[b]);
    }
    template<class F> void scatter(double v,F emit) const {
        if(a>=0) emit(a,(1-f)*v);
        if(b>=0 && f!=0) emit(b,f*v);
    }
};
struct System {
    int n;
    Values r,K;
    detail::Parallel* parallel;
    detail::Rows rows;
    System(int size,bool jac,detail::Parallel* backend)
        :n(size),r(size),K(jac && !backend?size_t(size)*size:0),
         parallel(backend),rows(jac && backend?size:0){}
    void residual(Slot i,double v) {
        i.scatter(v,[&](int a,double f){r[a]+=f;});
    }
    void tangent(Slot i,Slot j,double v) {
        if(i.a<0 || j.a<0 || v==0.) return;
        i.scatter(v,[&](int a,double f){
            j.scatter(f,[&](int b,double z){
                if(parallel) rows[a][b]+=z;
                else K[a+n*b]+=z;
            });
        });
    }
    Values correction() {
        if(parallel) return parallel->correct(rows);
        std::vector<int> piv(n);
        int nrhs=1,info=0;
        for(auto& v:r) v=-v;
        dgesv_(&n,&nrhs,K.data(),&n,piv.data(),r.data(),&n,&info);
        if(info!=0) throw StepRejected("valve: LU failed at "+std::to_string(info));
        maxnorm(r);
        return std::move(r);
    }
};

// One immutable time map per trial substep. BE starts BDF2. Pressure
// is algebraic and stays at the endpoint. Neither a failed trial nor an
// inner Newton iteration changes the pair of accepted histories.
struct TrialStep {
    const State& accepted;
    const State& older;
    const double h;
    const TimeDerivative derivative;
    State reference;

    TrialStep(const Parameters& p,const State& now,const State& prior,double dt,double prior_dt)
        : accepted(now),older(prior),h(dt),
          derivative(time_derivative(p.bdf2?TimeScheme::bdf2:TimeScheme::backward_euler,dt,prior_dt)),
          reference(now) {
        if(derivative.order==1) return;
        auto project=[&](Points& values,const Points& history) {
            for(size_t i=0;i<values.size();++i) for(int c=0;c<3;++c)
                values[i][c]=derivative.reference(values[i][c],history[i][c]);
        };
        project(reference.velocity,older.velocity);
        project(reference.displacement,older.displacement);
        project(reference.x,older.x);
        project(reference.v,older.v);
    }
};

struct Problem {
    Parameters p;
    Anatomy m;
    Shell shell;
    int n=0,lambda=0;
    std::vector<Slot> vel,mesh,pressure,leaf;
    Values mass;
    detail::Parallel* parallel;
    SurfaceSlice slice;
    explicit Problem(const Parameters& params,detail::Parallel* backend=nullptr)
        : p(params),m(backend?std::move(backend->part.local):anatomy(p)),shell(m.leaf,m.faces,p.young,.32,p.thickness),
          vel(3*m.grid.size()),mesh(3*m.nf),pressure(m.nf),leaf(3*m.leaf.size()),mass(m.leaf.size()),parallel(backend) {
        if(p.gap_resolution<0 || p.gap_resolution>32 || (p.gap_resolution && m.tips.size()<2))
            throw std::invalid_argument("gap flux requires double, triple or root and resolution 1..32");
        for(double a:{p.young,p.wall_young,p.viscosity,p.normal,p.tangential,p.contact_k,p.period,p.dt})
            if(!std::isfinite(a)||a<=0) throw std::invalid_argument("valve: invalid positive coefficient");
        if(!std::isfinite(p.metric_dt) || p.metric_dt<0.) throw std::invalid_argument("valve: invalid VMS metric time");
        if(!std::isfinite(p.pressure) || !std::isfinite(p.closing_bias) || p.quadrature<0 || p.quadrature>12)
            throw std::invalid_argument("valve: invalid load or quadrature");
        for(int i=0;i<int(m.grid.size());++i) {
            const bool wall=m.boundary(i),end=m.end(i);
            for(int c=0;c<3;++c) {
                if(wall?(!m.wall.empty() && !end):(!end || c==2))
                    vel[3*i+c]={n++};
                if(i<m.nf && !m.wall.empty() && !end)
                    mesh[3*i+c]=wall?vel[3*i+c]:Slot{n++};
            }
            if(i<m.nf) pressure[i]={n++};
        }
        for(int i=0;i<int(m.leaf.size());++i) {
            const auto& a=m.seam[i];
            for(int c=0;c<3;++c) {
                leaf[3*i+c]=a.left<0?Slot{n++}:
                    Slot{vel[3*a.left+c].a,vel[3*a.right+c].a,a.fraction};
            }
        }
        if((p.linear_multiplier && !p.multiplier) ||
           (p.moment_compliance && (!p.linear_multiplier || !(*p.moment_compliance>=0.) ||
                                    !std::isfinite(*p.moment_compliance))))
            throw std::invalid_argument("valve: incompatible normal constraint");
        lambda=n;
        if(p.multiplier) n+=static_cast<int>(m.faces.size())*(p.linear_multiplier?3:1);
        if(parallel) {
            // Assign exactly one independent representative to each shared
            // fluid/wall velocity. Interpolated attachments are not DOFs.
            slice={std::size_t(parallel->rank),std::size_t(parallel->size)};
            const auto& part=parallel->part;
            const int base=7*static_cast<int>(part.owner.size());
            std::vector<detail::Unknown> dofs(n);
            for(int i=0;i<int(m.grid.size());++i) {
                const int g=part.global_node[i],owner=part.owner[g];
                for(int c=0;c<3;++c) {
                    const auto u=vel[3*i+c];
                    if(u.a>=0) dofs[u.a]={7*g+c,owner,m.boundary(i)?detail::wall:detail::fluid};
                    if(i<m.nf && !m.boundary(i)) {
                        const auto w=mesh[3*i+c];
                        if(w.a>=0) dofs[w.a]={7*g+4+c,owner,detail::mesh};
                    }
                }
                if(i<m.nf) dofs[pressure[i].a]={7*g+3,owner,detail::pressure};
            }
            for(int j=0;j<int(leaf.size());++j) if(m.seam[j/3].left<0)
                dofs[leaf[j].a]={base+j,(j/3)%parallel->size,detail::leaflet};
            for(int i=lambda;i<n;++i)
                dofs[i]={base+int(leaf.size())+i-lambda,(i-lambda)%parallel->size,detail::traction};
            parallel->layout(dofs);
        }
        for(auto t:m.faces) {
            const auto tri=triangle_geometry({m.leaf[t[0]],m.leaf[t[1]],m.leaf[t[2]]},
                                             Vec{0,0,-10});
            for(int i:t) mass[i]+=tri.area*p.thickness/3.;
        }
    }
    State initial() const {
        return {0,Points(m.grid.size()),Points(m.grid.size()),m.leaf,Points(m.leaf.size()),Values(m.nf)};
    }
    State recover(const TrialStep& step,const Values& y) const {
        const double dt=step.derivative.effective_dt;
        State s=step.reference;
        s.time=step.accepted.time+step.h;
        for(int i=0;i<int(m.grid.size());++i) {
            for(int c=0;c<3;++c) {
                s.velocity[i][c]=vel[3*i+c].value(y);
                s.displacement[i][c]+=dt*(i<m.nf?mesh[3*i+c].value(y):s.velocity[i][c]);
            }
            if(i<m.nf) s.pressure[i]=pressure[i].value(y);
        }
        for(int i=0;i<int(m.leaf.size());++i) for(int c=0;c<3;++c) {
            s.v[i][c]=leaf[3*i+c].value(y);
            s.x[i][c]+=dt*s.v[i][c];
        }
        return s;
    }

    System evaluate(const TrialStep& step,const Values& y,bool jac,Diagnostics& d) const {
        System a(n,jac,parallel);
        const auto s=recover(step,y);
        Points grid(m.grid.begin(),m.grid.begin()+m.nf);
        for(int i=0;i<m.nf;++i) for(int c=0;c<3;++c) grid[i][c]+=s.displacement[i][c];
        if(!parallel) {
            assemble(step,y,jac,d,a,s,grid,nullptr);
            return a;
        }
        // Do not enter the host election or residual exchange while a peer
        // is leaving an invalid local geometry trial.
        std::vector<int> candidates;
        parallel->trial([&] {
            if(p.quadrature>0) candidates=candidate_hosts(grid,m.fluid,parallel->part.fluid_id,s.x,m.faces,p.quadrature);
        });
        const auto mask=parallel->select(candidates);
        parallel->trial([&] { assemble(step,y,jac,d,a,s,grid,&mask); });
        parallel->finish(a.r,d);
        return a;
    }

    void assemble(const TrialStep& step,const Values& y,bool jac,Diagnostics& d,System& a,
                  const State& s,const Points& grid,const std::vector<unsigned char>* mask) const {
        const auto& old=step.reference;
        const double dt=step.derivative.effective_dt;
        d={};
        d.last_dt=step.h;

        const double phase=2*pi*s.time/p.period;
        d.load=p.pressure*(std::cos(2*phase)-std::cos(phase)-p.closing_bias*(1.-std::cos(phase)));
        for(int i=0;i<m.nf;++i) {
            if(m.boundary(i)) d.wall_motion=std::max(d.wall_motion,mag(s.displacement[i]));
        }
        // The reference extension residual has no physical virtual work
        // on wall rows. Its trial trace still enters every fluid derivative.
        for(auto t:m.fluid) {
            FsiElementData data({m.grid[t[0]],m.grid[t[1]],m.grid[t[2]],m.grid[t[3]]});
            data.fluid={1.,p.viscosity,dt,0.,true,0.};
            // Refining the time grid should leave the VMS model unchanged in
            // a temporal convergence test. Otherwise retain step-scaled VMS.
            data.regular_metric_dt=p.metric_dt>0?p.metric_dt:step.h;
            // Bulk VMS uses the original volume strong residual. The IB
            // traction is integrated separately as a surface weak form.
            data.residual_vms=true;
            data.inlet_pressure=d.load;
            data.backflow_stabilization=.5;
            Tet4Ale::State<double> q{};
            std::array<Slot,28> row{},col{};
            std::array<Vec,4> current{},previous{},older{};
            for(int l=0;l<4;++l) {
                const int i=t[l];
                current[l]=grid[i];
                for(int c=0;c<3;++c) {
                    const int j=7*l+c;
                    q[j]=s.velocity[i][c];
                    q[j+4]=s.displacement[i][c];
                    data.previous_fluid[4*l+c]=old.velocity[i][c];
                    data.previous_mesh[l][c]=old.displacement[i][c];
                    previous[l][c]=m.grid[i][c]+step.accepted.displacement[i][c];
                    older[l][c]=m.grid[i][c]+step.older.displacement[i][c];
                    row[j]=col[j]=vel[3*i+c];
                    col[j+4]=mesh[3*i+c];
                    if(!m.boundary(i)) row[j+4]=col[j+4];
                }
                row[7*l+3]=col[7*l+3]=pressure[i];
                q[7*l+3]=s.pressure[i];
            }
            const auto geometry=tet4_geometry(current);
            const double volume=geometry.volume;
            for(int l=0;l<4;++l) for(int c=0;c<3;++c)
                d.mesh_flux+=volume*geometry.gradients[l][c]*mesh[3*t[l]+c].value(y);
            d.min_volume_ratio=std::min(d.min_volume_ratio,volume/data.reference_geometry.volume);
            // Differentiate the volumes themselves. The determinant of an
            // extrapolated position is not the extrapolated volume.
            const double prior_volume=tet4_geometry(previous).volume;
            const double reference_volume=step.derivative.order==2?
                step.derivative.reference(prior_volume,tet4_geometry(older).volume):prior_volume;
            d.volume_rate+=(volume-reference_volume)/dt;
            for(int k=0;k<4;++k) {
                const Tri f{(k+1)%4,(k+2)%4,(k+3)%4};
                const int i=t[f[0]],j=t[f[1]],l=t[f[2]];
                if(!m.end(i)||!m.end(j)||!m.end(l)) continue;
                const auto face=triangle_geometry({grid[i],grid[j],grid[l]},grid[t[k]]);
                const double flux=face.area*(s.velocity[i][2]+s.velocity[j][2]+s.velocity[l][2])/3.;
                if(m.inlet(i)) { data.inlet_faces.push_back(f); d.flow_in+=flux; }
                else { data.rcr_backflow_faces.push_back(f); d.flow_out+=flux; }
            }
            FsiElementResult e;
            if(jac) e=fsi_element(data,q);
            else e.residual=fsi_element_residual(data,q);
            for(int i=0;i<28;++i) {
                a.residual(row[i],e.residual[i]);
                if(jac && row[i].a>=0) for(int j=0;j<28;++j)
                    a.tangent(row[i],col[j],e.tangent[28*i+j]*(j%7>=4?dt:1.));
            }
        }
        SolidParameters wall;
        wall.young=p.wall_young;
        wall.poisson=.4;
        wall.density=1.;
        wall.dt=dt;
        wall.law=SolidLaw::neo_hookean;
        for(auto t:m.wall) {
            Tet4Vector::State<double> v{},D{},v0{};
            std::array<Slot,12> index{};
            for(int i=0;i<12;++i) {
                const int j=t[i/3],c=i%3;
                index[i]=vel[3*j+c];
                v[i]=s.velocity[j][c];
                v0[i]=old.velocity[j][c];
                D[i]=old.displacement[j][c];
            }
            const auto g=tet4_geometry({m.grid[t[0]],m.grid[t[1]],m.grid[t[2]],m.grid[t[3]]});
            const auto e=solid_element(g,wall,v,D,v0,jac);
            for(int i=0;i<12;++i) {
                a.residual(index[i],e.residual[i]);
                if(jac) for(int j=0;j<12;++j) a.tangent(index[i],index[j],e.tangent[12*i+j]);
            }
        }
        Points r(m.leaf.size()),rf(m.nf);
        // Surface terms have unique integration owners independent of the
        // row partition. Wall attachments scatter through the same trace.
        {
            Add material;
            if(jac) material=[&](int i,int j,double z){a.tangent(leaf[i],leaf[j],dt*z);};
            d.energy=shell.assemble(s.x,r,material,slice);
            if(m.tips.size()>1) d.contact=contact(s.x,m.faces,m.label,p.thickness,p.contact_k,r,material,slice);
            for(std::size_t i=slice.first;i<mass.size();i+=slice.stride) for(int c=0;c<3;++c) {
                r[i][c]+=mass[i]*(s.v[i][c]-old.v[i][c])/dt;
                if(jac) a.tangent(leaf[3*i+c],leaf[3*i+c],mass[i]/dt);
            }
        }
        // Convert the moving quadrature derivative to velocity coordinates.
        const int cut=3*m.nf;
        const int extra=cut+static_cast<int>(leaf.size());
        Values l(y.begin()+lambda,y.end()),rh(l.size());
        const std::vector<int> groups{};
        const double compliance=p.linear_multiplier?p.moment_compliance.value_or(1./p.normal):0.;
        IBMultiplier lag{l,rh,groups,p.linear_multiplier,compliance};
        auto physical=[&](int i){return i<cut?vel[i]:i<extra?leaf[i-cut]:Slot{lambda+i-extra};};
        Add speed,geometry;
        if(jac) {
            speed=[&](int i,int j,double z){a.tangent(physical(i),physical(j),z);};
            geometry=[&](int i,int j,double z){a.tangent(physical(i),j<cut?mesh[j]:leaf[j-cut],dt*z);};
        }
        const Points uf(s.velocity.begin(),s.velocity.begin()+m.nf);
        d.ib=immersed(grid,m.fluid,uf,s.x,m.faces,s.v,p.normal,p.tangential,rf,r,
                      speed,geometry,p.quadrature,p.multiplier?&lag:nullptr,mask);
        for(int i=0;i<int(l.size());++i) a.residual({lambda+i},rh[i]);
        for(int i=0;i<cut;++i) a.residual(vel[i],rf[i/3][i%3]);
        for(int i=0;i<int(leaf.size());++i) a.residual(leaf[i],r[i/3][i%3]);
        for(int i:m.tips) {
            d.tip_radius+=std::hypot(s.x[i][0],s.x[i][1])/m.tips.size();
            d.tip_height+=s.x[i][2]/m.tips.size();
        }
        d.residual=maxnorm(a.r);
        if(!std::isfinite(d.load) || !std::isfinite(d.mesh_flux) ||
           !std::isfinite(d.volume_rate) || !std::isfinite(d.ib.power) ||
           !std::isfinite(d.ib.constraint_power) || !std::isfinite(d.ib.moment_power) ||
           !std::isfinite(d.ib.flux) || !std::isfinite(d.ib.abs_flux))
            throw StepRejected("valve: invalid diagnostics");
    }

    double step_limit(const Points& x,const Points& dx) const {
        if(!parallel) return contact_step_limit(x,dx,m.faces,m.label);
        double bound=1.;
        parallel->trial([&]{bound=contact_step_limit(x,dx,m.faces,m.label,.8,slice);});
        return parallel->minimum_step(bound);
    }

    State advance(const TrialStep& step,Diagnostics& d) const {
        const State& old=step.accepted;
        const double dt=step.derivative.effective_dt;
        Values y(n,0.);
        // Start with the accepted geometry even for BDF2. A zero velocity
        // predictor would extrapolate surfaces through a contact partner.
        if(step.derivative.order==2) {
            for(int i=0;i<int(m.grid.size());++i) for(int c=0;c<3;++c) {
                const auto j=i<m.nf?mesh[3*i+c]:vel[3*i+c];
                if(j.a>=0) y[j.a]=(old.displacement[i][c]-step.reference.displacement[i][c])/dt;
            }
            for(int i=0;i<int(m.leaf.size());++i) if(m.seam[i].left<0)
                for(int c=0;c<3;++c)
                    y[leaf[3*i+c].a]=(old.x[i][c]-step.reference.x[i][c])/dt;
        }
        for(int it=0;it<22;++it) {
            auto a=evaluate(step,y,true,d);
            if(d.residual<1.e-9) {
                d.iterations=it;
                auto s=recover(step,y);
                if(m.tips.size()>1) {
                    Points delta=s.x;
                    for(size_t j=0;j<delta.size();++j)
                        for(int c=0;c<3;++c) delta[j][c]-=old.x[j][c];
                    if(step_limit(old.x,delta)<1.)
                        throw StepRejected("valve: unresolved contact trajectory");
                }
                return s;
            }
            const auto dy=a.correction();
            double alpha=1.;
            if(m.tips.size()>1) {
                const auto s=recover(step,y);
                Points delta(m.leaf.size());
                for(int j=0;j<int(leaf.size());++j) delta[j/3][j%3]=dt*leaf[j].value(dy);
                alpha=step_limit(s.x,delta);
            }
            bool reduced=false;
            for(int line=0;line<16;++line,alpha*=.5) {
                Values z=y;
                for(int i=0;i<n;++i) z[i]+=alpha*dy[i];
                Diagnostics trial;
                try {
                    evaluate(step,z,false,trial);
                    if(trial.residual<=(1.-1.e-4*alpha)*d.residual) {
                        y.swap(z);
                        reduced=true;
                        break;
                    }
                } catch(const StepRejected&) {
                    // Trial ALE or material inversion. No history is committed.
                } catch(const std::domain_error&) {
                    // A trial may leave the host mesh or cross a leaflet.
                }
            }
            if(!reduced) throw StepRejected("valve: line search failed");
        }
        throw StepRejected("valve: Newton iteration limit");
    }
};
} // namespace

State solve(const Parameters& p,int steps,const Observer& observe) {
    return detail::integrate(p,steps,observe,nullptr);
}

State detail::integrate(const Parameters& p,int steps,const Observer& observe,detail::Parallel* backend) {
    if(steps<1 || steps==std::numeric_limits<int>::max()) throw std::invalid_argument("valve: positive step count required");
    Problem problem(p,backend);
    State s=problem.initial(),older=s;
    double dt=p.dt,prior_dt=0.;
    for(int i=1;i<=steps;++i) {
        const double target=i*p.dt;
        if(!std::isfinite(target) || target<=s.time) throw std::invalid_argument("invalid end time");
        int retries=0,iterations=0;
        Diagnostics d;
        while(target-s.time>32*std::numeric_limits<double>::epsilon()*target) {
            dt=std::min(dt,target-s.time);
            if(s.time+dt<=s.time) throw std::runtime_error("valve: time step underflow");
            try {
                State next=problem.advance(TrialStep(p,s,older,dt,prior_dt),d);
                older=std::move(s);
                prior_dt=dt;
                s=std::move(next);
                iterations+=d.iterations;
                dt=std::min(2*dt,p.dt);
            } catch(const StepRejected& e) {
                if(dt<=p.dt/128) throw std::runtime_error(std::string(e.what())+" at t="+std::to_string(s.time));
                ++retries;
                dt*=.5;
            }
        }
        d.retries=retries;
        d.iterations=iterations;
        // Postprocess only accepted states, outside all residual trials.
        if(observe && p.gap_resolution)
            d.gaps=backend?backend->measure_gaps(problem.m,s,p.gap_resolution):
                           gap_flux(problem.m,s,p.gap_resolution);
        if(observe) observe(i,problem.m,s,d);
    }
    return s;
}

double check_linearization(const Parameters& p,bool engage) {
    Problem problem(p);
    auto s=problem.initial();
    if(engage) {
        if(problem.m.tips.size()<2) throw std::invalid_argument("valve: need multiple patches");
        for(int i:problem.m.tips) for(int c=0;c<2;++c) s.x[i][c]*=.82;
    }
    const int n=problem.n;
    Values y(n),v(n),a(n),b(n);
    const double eps=2.e-7;
    for(int j=0;j<n;++j) {
        y[j]=.007*std::sin(1.567*j+.3);
        v[j]=std::cos(1.654*j+.24);
        a[j]=y[j]+eps*v[j];
        b[j]=y[j]-eps*v[j];
    }
    Diagnostics d;
    const TrialStep step(p,s,s,p.dt,p.dt);
    auto sys=problem.evaluate(step,y,true,d);
    if(engage && !d.contact.active) throw std::runtime_error("valve: contact probe inactive");
    const auto ra=problem.evaluate(step,a,false,d).r;
    const auto rb=problem.evaluate(step,b,false,d).r;
    double error=0;
    for(int i=0;i<n;++i) {
        double jv=0;
        for(int j=0;j<n;++j) jv+=sys.K[i+n*j]*v[j];
        const double fd=(ra[i]-rb[i])/(2*eps);
        if(!std::isfinite(jv) || !std::isfinite(fd)) throw std::runtime_error("nonfinite Jv probe");
        error=std::max(error,std::abs(jv-fd)/(1.+std::abs(jv)));
    }
    return error;
}
} // namespace eonsim::valve

