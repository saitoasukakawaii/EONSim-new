/** Pulsatile, dimensionless regression on a synthetic arch with four fixed
 * Windkessel ports. All MPI gathers below belong to the small-test oracle.
 * The solver sees only the normal owned+ghost layout and local ports.
 */
#include "eonsim/nurbs_fsi_solver.hpp"
#include "nurbs_branched.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace {
using namespace eonsim;
using namespace eonsim::iga;
using Vector=std::vector<double>;
using Index=std::size_t;
using Four=std::array<double,4>;

// Descending outlet followed by the three branches in arch flow order.
// Zero distal pressure. Rp, Rd and C are synthetic, not fitted to data.
const std::array<RcrOutlet,4> circuits{{
    {11,.5,1.5,.3,0.,0.}, {12,2.,6.,.09,0.,0.},
    {13,2.5,7.5,.08,0.,0.}, {14,3.,9.,.07,0.,0.}
}};

void require(bool ok,const char* message) { if(!ok) throw std::runtime_error(message); }
void option(const char* key,const char* value) { EONSIM_PETSC(PetscOptionsSetValue(nullptr,key,value)); }
template<class Weights>
double flux(const Weights& weights,const Vector& x) {
    double q=0.;
    for(const auto& [row,w]:weights) q+=x.at(row)*w;
    return q;
}

struct Phase {
    Vector state,displacement;
    Four q{},p{},pc{};
    std::array<double,3> branch{};
    double frequency=0.;
};

// Over a period compare terminal flux with the volume swept by the moving
// inner wall. Include branch panels when present. Interpolate
// between endpoint control nets; the vector area is quadratic along that
// path, so two Gauss samples integrate the geometric volume change.
double swept_volume(const aorta::Branched& arch,const Phase& from,const Phase& to) {
    double volume=0.;
    for(Index k=0;k<arch.patches.size();++k) {
        if(!arch.patches[k].trace_controls()) continue;
        const auto& rows=arch.rows[k];
        const auto nf=arch.patches[k].fluid_controls();
        const auto inner=nf-arch.patches[k].trace_controls();
        const auto reference=arch.fluid_reference(k);
        for(double t:{.5-std::sqrt(1./12.),.5+std::sqrt(1./12.)}) {
            auto patch=reference;
            for(Index a=0;a<nf;++a) for(int d=0;d<3;++d) {
                const bool wall=a>=inner;
                const auto row=rows[(wall?4*a:4*nf+3*a)+d];
                const double start=wall?from.displacement[row]:from.state.empty()?0.:from.state[row];
                const double end=wall?to.displacement[row]:to.state[row];
                patch.control[a][d]+=(1.-t)*start+t*end;
            }
            for(const auto& [i,w]:fixed_flux_weights(patch,2,true))
                volume+=.5*w*(to.displacement[rows[i]]-from.displacement[rows[i]]);
        }
    }
    return volume;
}

// Relative L2 change across matching phases. Keep the four outlet signals
// and the distinct fields separate so that a large pressure cannot mask
// a drifting deformation or a slowly settling branch.
struct Difference {
    double delta=0.,scale=0.;
    void add(double x,double old) {
        delta+=(x-old)*(x-old);
        scale+=x*x;
    }
    double ratio() const { return std::sqrt(delta/std::max(scale,1.e-30)); }
};
struct Cycle {
    std::array<Difference,5> fields{};
    std::array<Difference,4> flows{},pressures{},capacitors{};
    Four sum_q{},sum_p{};
    std::array<double,3> peaks{};
    std::array<Difference,3> branch{};
    Difference frequency;
    double sum_in=0.,work=0.,loss=0.,storage=0.,wall=0.,residual=0.,balance=0.;
    long long iterations=0;

    void compare(const Phase& now,const Phase& last,const std::vector<int>& field) {
        frequency.add(now.frequency,last.frequency);
        for(Index k=0;k<branch.size();++k) branch[k].add(now.branch[k],last.branch[k]);
        for(Index i=0;i<now.state.size();++i) {
            fields[field[i]].add(now.state[i],last.state[i]);
            if(field[i]==1) fields[4].add(now.displacement[i],last.displacement[i]);
        }
        for(Index j=0;j<4;++j) {
            flows[j].add(now.q[j],last.q[j]);
            pressures[j].add(now.p[j],last.p[j]);
            capacitors[j].add(now.pc[j],last.pc[j]);
        }
    }
};

// For a frozen cycle of Q, one capacitor period maps c to a^N c + b.
// Replay from b/(1-a^N) and compare the terminal pressures at every phase.
// This tests the 0D transient independently of the coupled cycle changes.
double replay_error(const std::vector<Phase>& wave,double dt) {
    double worst=0.;
    for(Index j=0;j<4;++j) {
        const auto& o=circuits[j];
        const double loga=-std::log1p(dt/(o.distal_resistance*o.compliance));
        const double a=std::exp(loga);
        const auto advance=[&](double c,double q){return a*(c+dt*q/o.compliance);};
        double c=0.,peak=0.,error=0.;
        for(const auto& s:wave) c=advance(c,s.q[j]);
        c/=-std::expm1(loga*wave.size());
        const double start=c;
        for(const auto& s:wave) {
            c=advance(c,s.q[j]);
            const double pressure=c+o.proximal_resistance*s.q[j];
            peak=std::max(peak,std::abs(pressure));
            error=std::max(error,std::abs(pressure-s.p[j]));
        }
        require(std::abs(c-start)<1.e-12*(1.+std::abs(start)),"Nonclosing RCR replay");
        worst=std::max(worst,error/std::max(peak,1.e-15));
    }
    return worst;
}

struct Partition {
    AlgebraLayout layout;
    std::vector<PetscInt> constraints;
    std::vector<LocalFsiPatch> local;
    std::vector<FsiHistory> history;
    std::vector<LocalFsiRcr> ports;
    std::vector<Index> port_index,patch_index;
    std::vector<int> field;
    Vector profile,initial;

    Partition(const aorta::Branched& arch,int rank,int ranks) {
        const Index n=arch.fields.size();
        layout.global=static_cast<PetscInt>(n);
        layout.begin=layout.global*rank/ranks;
        layout.owned=layout.global*(rank+1)/ranks-layout.begin;
        for(const auto* name:{"fluid","solid","pressure","mesh"}) layout.fields[name]={};
        for(const auto& name:arch.fields) {
            const std::string_view f=name;
            field.push_back(f=="fluid"?0:f=="solid"?1:f=="pressure"?2:3);
        }
        std::vector<PetscInt> slot(n,-1);
        const auto append=[&](Index row) {
            if(slot.at(row)<0) {
                slot[row]=static_cast<PetscInt>(layout.local_to_global.size());
                layout.local_to_global.push_back(static_cast<PetscInt>(row));
            }
            return slot[row];
        };
        for(PetscInt i=layout.begin;i<layout.begin+layout.owned;++i) {
            append(i);
            layout.fields[arch.fields[i]].push_back(i);
        }
        for(Index i=0;i<arch.constraints.size();++i) {
            const auto row=arch.constraints[i];
            if(slot.at(row)<0) continue;
            constraints.push_back(static_cast<PetscInt>(row));
            profile.push_back(arch.profile.at(i));
        }
        for(Index k=rank;k<arch.patches.size();k+=ranks) {
            patch_index.push_back(k);
            local.push_back({arch.patches[k],{}});
            history.push_back(local.back().patch.rest());
            for(const auto row:arch.rows.at(k)) local.back().local.push_back(append(row));
        }
        // Each rank integrates whole patches. Each port has a single, separate
        // integration owner. Add any missing support to the normal halo.
        for(int j=0;j<4;++j) if((j+1)%ranks==rank) {
            port_index.push_back(j);
            ports.push_back({circuits[j],circuits[j].initial_capacitor_pressure,{}});
            for(const auto& [row,w]:arch.outlets[j]) ports.back().weights.emplace_back(append(row),w);
        }
        initial.resize(layout.local_to_global.size());
    }
};

Phase check_step(MPI_Comm comm,const aorta::Branched& arch,const Partition& part,
                 const FsiParameters& p,const FsiStepResult& step,const Phase& old,
                 double drive,Cycle& cycle) {
    const auto& sol=step.nonlinear;
    const auto& layout=part.layout;
    const auto n=arch.fields.size();
    Phase s;
    s.state.resize(n);
    s.displacement=old.displacement;
    Vector residual(n);
    std::copy_n(sol.values.begin(),layout.owned,s.state.begin()+layout.begin);
    MPI_Allreduce(MPI_IN_PLACE,s.state.data(),static_cast<int>(n),MPI_DOUBLE,MPI_SUM,comm);
    for(Index i=0;i<part.initial.size();++i)
        require(sol.values.at(i)==s.state[layout.local_to_global[i]],"Branch halo mismatch");
    for(Index i=0;i<n;++i) if(part.field[i]==1) s.displacement[i]+=p.dt*s.state[i];
    for(Index j=0;j<part.local.size();++j) {
        const auto& rows=arch.rows.at(part.patch_index[j]);
        const auto& patch=part.local[j].patch;
        const auto& next=step.next.at(j);
        const auto r=patch.residual(p,part.history[j],next.state);
        for(Index i=0;i<rows.size();++i) {
            require(next.state.at(i)==s.state[rows[i]],"Inconsistent shared state");
            residual[rows[i]]+=r.at(i);
        }
        const auto nf=patch.fluid_controls(),nt=patch.trace_controls();
        for(Index b=0;b<next.displacement.size();++b) for(int d=0;d<3;++d) {
            const Index slot=b<nt?4*(nf-nt+b)+d:4*nf+3*(nf-nt+b-nt)+d;
            const double value=next.displacement[b][d];
            require(std::abs(s.displacement[rows.at(slot)]-value)<1.e-11,"Wall history mismatch");
        }
    }
    MPI_Allreduce(MPI_IN_PLACE,residual.data(),static_cast<int>(n),MPI_DOUBLE,MPI_SUM,comm);
    for(const auto& component:arch.crown_weights)
        cycle.wall=std::max(cycle.wall,std::abs(flux(component,s.displacement)));
    if(arch.elastic) for(Index k=0;k<s.branch.size();++k) {
        s.branch[k]=flux(arch.branch_weights[k],s.displacement);
        cycle.peaks[k]=std::max(cycle.peaks[k],std::abs(s.branch[k]));
    }
    if(p.lagged_flow) {
        s.frequency=2./p.metric_time_step();
        require(step.next_flow && step.next_flow->relative2>0. && step.next_flow->acceleration2>0.,
                "Missing pulsatile flow integrals");
        if(old.state.empty()) {
            // A serial patch sum checks the distributed reduction before
            // any of the solver's histories are committed.
            FsiFlowNorms total;
            for(Index k=0;k<arch.patches.size();++k) {
                const auto& patch=arch.patches[k];
                Vector local;
                for(auto row:arch.rows[k]) local.push_back(s.state.at(row));
                FsiFlowNorms v;
                patch.advance(p,patch.rest(),local,&v);
                total.acceleration2+=v.acceleration2;
                total.relative2+=v.relative2;
            }
            require(std::abs(total.acceleration2-step.next_flow->acceleration2)<1.e-12*total.acceleration2 &&
                    std::abs(total.relative2-step.next_flow->relative2)<1.e-12*total.relative2,
                    "Distributed ALE integrals disagree with full arch");
        }
    }
    const double inlet=-flux(arch.inlet,s.state);
    require(inlet>0.,"Missing inflow");
    cycle.sum_in+=inlet;
    require(step.next_ports.size()==part.ports.size(),"Missing port state");
    std::array<double,12> samples{};
    for(Index k=0;k<part.ports.size();++k) {
        const auto j=part.port_index[k];
        const auto& port=step.next_ports[k];
        require(port.tag==circuits[j].tag && part.ports[k].capacitor==old.pc[j],"RCR history mismatch");
        samples[3*j]=port.flow; samples[3*j+1]=port.pressure; samples[3*j+2]=port.capacitor;
    }
    MPI_Allreduce(MPI_IN_PLACE,samples.data(),12,MPI_DOUBLE,MPI_SUM,comm);
    for(Index j=0;j<4;++j) {
        const auto& o=circuits[j];
        const double q=s.q[j]=flux(arch.outlets[j],s.state);
        const double pb=s.p[j]=samples[3*j+1],pc=s.pc[j]=samples[3*j+2];
        const double dc=pc-old.pc[j];
        const double ode=o.compliance*dc/p.dt+pc/o.distal_resistance-q;
        require(std::abs(q-samples[3*j])<1.e-11 && std::abs(ode)<1.e-11 &&
                std::abs(pb-pc-o.proximal_resistance*q)<1.e-11,"Windkessel balance failed");
        cycle.balance=std::max(cycle.balance,std::abs(ode));
        cycle.sum_q[j]+=q;
        cycle.sum_p[j]+=pb;
        for(const auto& [row,w]:arch.outlets[j]) residual.at(row)+=w*pb;
        // Test the BE power identity including its numerical dissipation.
        const double work=p.dt*pb*q;
        const double storage=.5*o.compliance*dc*(pc+old.pc[j]);
        const double loss=p.dt*(o.proximal_resistance*q*q+pc*pc/o.distal_resistance)
                         +.5*o.compliance*dc*dc;
        require(std::abs(work-storage-loss)<1.e-12*(1.+std::abs(work)),"Port work mismatch");
        cycle.work+=work; cycle.storage+=storage; cycle.loss+=loss;
    }
    for(PetscInt i=0;i<layout.owned;++i)
        require(std::abs(sol.raw_residual.at(i)-residual[layout.begin+i])<2.e-9,"Raw residual mismatch");
    for(Index i=0;i<arch.constraints.size();++i) {
        const auto row=arch.constraints[i];
        require(std::abs(s.state[row]-drive*arch.profile.at(i))<1.e-11,"Boundary mismatch");
        residual[row]=0.;
    }
    for(double r:residual) {
        require(std::abs(r)<2.e-9,"Nonzero free residual");
        cycle.residual=std::max(cycle.residual,std::abs(r));
    }
    cycle.iterations+=sol.linear_iterations;
    return s;
}

void check_pc(const FsiStepResult& step,bool enabled) {
    require(step.nonlinear.matrix_free_actions>0 && step.nonlinear.true_residual_checks>0 &&
            step.tensor_pc_applications>0 && step.velocity_levels>=2,"Missing FSI actions or Q1 MG");
    require(step.rcr_pc_responses==4*step.rcr_pc_updates &&
            step.rcr_pc_applications==(enabled?step.tensor_pc_applications:0) &&
            (enabled?step.rcr_pc_updates>0:step.rcr_pc_updates==0),"Unexpected impedance PC use");
}

void verify(MPI_Comm comm) {
    int rank=0,ranks=0;
    MPI_Comm_rank(comm,&rank);
    MPI_Comm_size(comm,&ranks);
    require(ranks==1||ranks==2||ranks==4,"Use 1, 2 or 4 MPI ranks");
    PetscInt cycles=8,steps=16,rule=0,level=0;
    PetscInt trunk=-1,panel=-1,axial=-1,mouth=-1,sweeps=1;
    PetscReal tol=.005,volume_tol=0.;
    PetscBool enabled=PETSC_TRUE,require_periodic=PETSC_FALSE,trace=PETSC_FALSE;
    PetscBool elastic=PETSC_FALSE,flow=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nurbs_elastic_branches",&elastic,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nurbs_flow_frequency",&flow,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nurbs_require_periodic",&require_periodic,nullptr));
    EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-nurbs_cycles",&cycles,nullptr));
    EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-nurbs_steps_per_cycle",&steps,nullptr));
    require(steps>=4,"Expected at least four steps per period");
    // A time refinement alone keeps the same physical period.
    PetscReal dt=4./steps;
    EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-nurbs_cycle_dt",&dt,nullptr));
    EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-nurbs_cycle_tol",&tol,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nurbs_rcr_pc",&enabled,nullptr));
    EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-nurbs_fluid_gauss",&rule,nullptr));
    EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-nurbs_volume_tol",&volume_tol,nullptr));
    EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-nurbs_branch_level",&level,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nurbs_phase_trace",&trace,nullptr));
    EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-nurbs_trunk_wall_level",&trunk,nullptr));
    EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-nurbs_panel_level",&panel,nullptr));
    EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-nurbs_branch_axial_level",&axial,nullptr));
    EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-nurbs_mouth_level",&mouth,nullptr));
    EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-nurbs_solid_sweeps",&sweeps,nullptr));
    require(level==0 || level==1,"Expected branch level zero or one");
    require(trunk>=-1 && trunk<=3 && panel>=-1 && panel<=3 && axial>=-1 && axial<=2,
            "Invalid NURBS wall or branch axial refinement");
    require(mouth>=-1 && mouth<=2,"Invalid NURBS mouth refinement");
    require(elastic || panel==-1,"Panel refinement requires elastic branches");
    require(rule>=0 && rule<=4 && volume_tol>=0. && std::isfinite(volume_tol),
            "Invalid NURBS quadrature or volume tolerance");
    require(cycles>=2 && dt>0. && tol>0. && std::isfinite(dt*steps*cycles) &&
            std::isfinite(tol),"Invalid NURBS cycle parameters");
    option("-ksp_type","fgmres");
    option("-ksp_pc_side","right");
    option("-ksp_norm_type","unpreconditioned");
    option("-ksp_gmres_cgs_refinement_type","refine_always");
    option("-ksp_gmres_restart","250");
    option("-ksp_max_it","1000");
    option("-ksp_rtol","1e-9");
    option("-ksp_atol","1e-13");
    option("-nonlinear_true_residual","true");
    option("-nonlinear_matrix_free_pc_interval","2");
    option("-pc_type","none");

    const aorta::Branched arch(static_cast<int>(rule),static_cast<int>(level),elastic,
                               static_cast<int>(trunk),static_cast<int>(panel),static_cast<int>(axial),
                               static_cast<int>(mouth));
    Partition part(arch,rank,ranks);
    FsiParameters p;
    p.dt=dt;
    p.young=200.;
    PetscReal metric=0.;
    EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-nurbs_stabilization_dt",&metric,nullptr));
    require(metric>=0. && std::isfinite(metric),"Invalid NURBS stabilization time");
    require(!flow || metric==0.,"Cannot prescribe stabilization time with flow frequency");
    p.stabilization_dt=metric;
    if(flow) p.lagged_flow.emplace();
    SolverConfig config;
    config.maximum_iterations=12;
    config.absolute_tolerance=1.e-11;
    config.relative_tolerance=1.e-9;
    FsiSolver solver(comm,part.layout,part.local,FsiPreconditioner::block_mg);
    const auto solve=[&](const Vector& bc,bool pc) {
        option("-nurbs_rcr_pc",pc?"true":"false");
        auto step=solver.solve(p,part.history,config,part.initial,part.constraints,bc,{},part.ports);
        check_pc(step,pc);
        // Each volume application visits the wall before and after the
        // pressure block. Count the extra visits for each RCR column too.
        require(step.solid_corrections==2LL*(sweeps-1)*(step.tensor_pc_applications+step.rcr_pc_responses),
                "Incorrect Q1 wall correction count");
        return step;
    };
    std::vector<Phase> previous(steps);
    Phase old;
    old.displacement.resize(arch.fields.size());
    for(Index j=0;j<4;++j) old.pc[j]=circuits[j].initial_capacitor_pressure;
    long long updates=0,applications=0,iterations=0,corrections=0;
    double elapsed=0.;
    const double omega=2.*std::acos(-1.)/steps;
    for(PetscInt c=0;c<cycles;++c) {
        Cycle cycle;
        const Phase start_of_cycle=old;
        for(PetscInt i=0;i<steps;++i) {
            const double drive=.015*(1.-.5*std::cos(omega*(i+1)));
            Vector bc=part.profile;
            for(double& v:bc) v*=drive;
            for(auto& port:part.ports) port.time=(double(c)*steps+i+1)*dt;
            // Compare identical histories and boundary conditions once. Only
            // the requested run commits state, even when its PC is disabled.
            const bool first=c==0&&i==0;
            FsiStepResult baseline;
            if(first) baseline=solve(bc,!enabled);
            const auto start=MPI_Wtime();
            auto step=solve(bc,enabled);
            elapsed+=MPI_Wtime()-start;
            if(first) {
                double diff=0.;
                for(Index k=0;k<part.initial.size();++k) {
                    const double ref=baseline.nonlinear.values.at(k);
                    const double d=std::abs(ref-step.nonlinear.values.at(k));
                    require(d<2.e-8*(1.+std::abs(ref)),"Impedance PC changed the solution");
                    diff=std::max(diff,d);
                }
                MPI_Allreduce(MPI_IN_PLACE,&diff,1,MPI_DOUBLE,MPI_MAX,comm);
                if(rank==0) std::cout<<"nurbs_cycle_baseline ranks="<<ranks<<" n="<<arch.fields.size()
                    <<" off_it="<<(enabled?baseline:step).nonlinear.linear_iterations
                    <<" on_it="<<(enabled?step:baseline).nonlinear.linear_iterations
                    <<" max_diff="<<diff<<'\n';
            }
            auto now=check_step(comm,arch,part,p,step,old,drive,cycle);
            if(trace && rank==0) {
                std::cout<<std::setprecision(14)<<"nurbs_phase cycle="<<c+1<<" phase="<<i+1
                         <<" t="<<(double(c)*steps+i+1)*dt<<" Qin="<<-flux(arch.inlet,now.state);
                for(Index j=0;j<4;++j)
                    std::cout<<" Q"<<circuits[j].tag<<'='<<now.q[j]<<" P"<<circuits[j].tag<<'='<<now.p[j]
                             <<" Pc"<<circuits[j].tag<<'='<<now.pc[j];
                for(Index d=0;d<3;++d)
                    std::cout<<" d"<<d<<'='<<flux(arch.crown_weights[d],now.displacement);
                if(elastic) for(Index j=0;j<now.branch.size();++j)
                    std::cout<<" branch_dy"<<j<<'='<<now.branch[j];
                if(flow) std::cout<<" omega="<<now.frequency;
                std::cout<<'\n';
            }
            if(c) cycle.compare(now,previous[i],part.field);
            previous[i]=now;
            old=std::move(now);
            corrections+=step.solid_corrections;
            updates+=step.rcr_pc_updates;
            applications+=step.rcr_pc_applications;
            part.initial=std::move(step.nonlinear.values);
            part.history=std::move(step.next);
            p.lagged_flow=step.next_flow;
            for(Index k=0;k<part.ports.size();++k)
                part.ports[k].capacitor=step.next_ports[k].capacitor;
        }
        iterations+=cycle.iterations;
        if(elastic) for(double peak:cycle.peaks) require(peak>1.e-12,"Inactive branch panel");
        require(cycle.wall>1.e-10 && cycle.loss>0.,"Missing wall response or port dissipation");
        for(Index j=0;j<4;++j) {
            double peak=0.;
            for(const auto& phase:previous) peak=std::max(peak,std::abs(phase.q[j]));
            require(peak>1.e-12,"Inactive RCR outlet");
            if(require_periodic && c+1==cycles)
                require(cycle.sum_q[j]>0.,"Nonpositive net outflow at periodic RCR outlet");
        }
        const double replay=replay_error(previous,dt);
        double state=0.,ports=0.;
        for(const auto& f:cycle.fields) state=std::max(state,f.ratio());
        for(Index j=0;j<4;++j)
            ports=std::max({ports,cycle.flows[j].ratio(),cycle.pressures[j].ratio(),
                            cycle.capacitors[j].ratio()});
        double branch_change=0.;
        for(const auto& d:cycle.branch) branch_change=std::max(branch_change,d.ratio());
        const bool periodic=c && std::max({state,ports,replay,branch_change,cycle.frequency.ratio()})<=tol;
        // Periodicity is an observed property, never inferred from a
        // successful time step or forced by a prescribed cycle count.
        if(require_periodic && c+1==cycles) require(periodic,"Last pulse still exceeds the cycle tolerance");
        if(rank==0) {
            const double swept=swept_volume(arch,start_of_cycle,old);
            double deficit=cycle.sum_in;
            for(auto q:cycle.sum_q) deficit-=q;
            const double closure=(deficit-swept/dt)/cycle.sum_in;
            require(std::isfinite(closure),"Nonfinite period volume budget");
            if(volume_tol>0. && c+1==cycles)
                require(std::abs(closure)<=volume_tol,"Last cycle exceeds the volume tolerance");
            std::cout<<std::setprecision(6)<<"nurbs_cycle cycle="<<c+1<<" Qin="<<cycle.sum_in/steps<<" Q=";
            for(double q:cycle.sum_q) std::cout<<q/steps<<',';
            std::cout<<" P=";
            for(double pressure:cycle.sum_p) std::cout<<pressure/steps<<',';
            std::cout<<" flow_gap="<<deficit/cycle.sum_in<<" swept="<<swept<<" volume_gap="<<closure
                     <<" wall="<<cycle.wall<<" r_inf="<<cycle.residual<<" ode="<<cycle.balance
                     <<" work="<<cycle.work<<" storage="<<cycle.storage<<" loss="<<cycle.loss;
            if(elastic) {
                std::cout<<" branch_peak_dy=";
                for(double peak:cycle.peaks) std::cout<<peak<<',';
                if(c) std::cout<<" branch_change="<<branch_change;
            }
            if(flow && c) std::cout<<" omega_change="<<cycle.frequency.ratio();
            if(c) std::cout<<" state_change="<<state<<" port_change="<<ports;
            std::cout<<" replay_error="<<replay<<" periodic="<<periodic<<" its="<<cycle.iterations<<'\n';
        }
    }
    MPI_Allreduce(MPI_IN_PLACE,&elapsed,1,MPI_DOUBLE,MPI_MAX,comm);
    if(rank==0) std::cout<<"nurbs_cycles ranks="<<ranks<<" cycles="<<cycles<<" steps="<<steps
        <<" level="<<level<<" dt="<<dt<<" tol="<<tol<<" gauss="<<std::max<PetscInt>(3,rule)
        <<" trunk_layers="<<arch.trunk_layers<<" panel_layers="<<(elastic?arch.panel_layers:0)
        <<" branch_spans="<<arch.branch_stations-2<<" mouth_spans="<<arch.mouth_width-2
        <<" solid_sweeps="<<sweeps
        <<" solid_corrections="<<corrections
        <<" elastic_branches="<<elastic<<" flow_frequency="<<flow
        <<(flow?" next_stabilization_dt=":" stabilization_dt=")<<p.metric_time_step()<<" volume_tol="<<volume_tol<<" iterations="<<iterations<<" rcr_updates="<<updates
        <<" rcr_applies="<<applications<<" solve_s="<<elapsed<<'\n';
}
} // namespace

int main(int argc,char** argv) {
    if(PetscInitialize(&argc,&argv,nullptr,nullptr)) return 1;
    try {
        EONSIM_PETSC(PetscPushErrorHandler(PetscReturnErrorHandler,nullptr));
        verify(PETSC_COMM_WORLD);
        EONSIM_PETSC(PetscPopErrorHandler());
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        MPI_Abort(PETSC_COMM_WORLD,1);
    }
    return PetscFinalize();
}
