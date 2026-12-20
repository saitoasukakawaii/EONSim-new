#pragma once
/** Time integration and accepted-state ownership shared by Tri3/P1, Quad4/Q1
 * and Tri3/P2. Space-dependent forcing, signatures and writers stay native.
 */
#include "scalar_assembly.hpp"
#include "../core/solve_log.hpp"
#include "eonsim/checkpoint.hpp"
#include "eonsim/time_integration.hpp"
#include "eonsim/time_step.hpp"
#include "eonsim/vtu.hpp"
#include <array>
#include <iostream>
#include <optional>

namespace eonsim::scalar_detail {

struct ScalarState {
    TimeStepper clock;
    TimeHistory history;
    std::vector<double> accepted,rate;
    bool ready=false;
    const bool bdf,alpha;

    ScalarState(const Config& config,std::vector<double> initial)
        :clock(config.scalar2d.dt,config.scalar2d.steps,config.time_control),
         history(initial.size()),accepted(std::move(initial)),rate(accepted.size()),
         bdf(config.time_integration.scheme==TimeScheme::bdf2),
         alpha(config.time_integration.scheme==TimeScheme::generalized_alpha) {}

    void restore(MPI_Comm comm,const ScalarSpace2D& space,const Config& config,std::uint64_t signature) {
        if(config.restart.empty())return;
        const std::string label=space.quadratic()?"P2":"scalar";
        local_stage(comm,label+" restart",[&] {
            if(space.quadratic()&&!config.scalar2d.transient)throw std::runtime_error("P2 restart requires diffusion");
            std::map<std::string,std::size_t> sizes{{"scalar",accepted.size()}};
            if(bdf)sizes.insert({{"previous",accepted.size()},{"time_metadata",1}});
            if(alpha)sizes.insert({{"rate",rate.size()},{"time_metadata",1}});
            const auto saved=read_checkpoint(config.restart,space.mesh(),signature,sizes);
            accepted=saved.fields.at("scalar");
            clock.restore(saved.step,saved.time,saved.next_dt,config.inspect,saved.time_correction);
            if(bdf) {
                history.previous=saved.fields.at("previous");
                history.previous_dt=saved.fields.at("time_metadata")[0];
                if(history.previous_dt<0||history.previous_dt>saved.time||(history.previous_dt==0&&!clock.at_event()))
                    throw std::runtime_error("Invalid "+label+" BDF2 history");
            }
            if(alpha) {
                rate=saved.fields.at("rate");
                const double r=saved.fields.at("time_metadata")[0];
                if((r!=0&&r!=1)||(r==0&&!clock.at_event()))throw std::runtime_error("Invalid "+label+" alpha history");
                ready=r==1;
            }
        });
        double times[]{double(clock.step),clock.time,clock.next_dt,bdf?history.previous_dt:double(ready),clock.correction()},lo[5],hi[5];
        MPI_Allreduce(times,lo,5,MPI_DOUBLE,MPI_MIN,comm);
        MPI_Allreduce(times,hi,5,MPI_DOUBLE,MPI_MAX,comm);
        for(int i=0;i<5;++i)if(lo[i]!=hi[i])throw std::runtime_error("Inconsistent "+label+" restart clock/history across ranks");
    }

    void checkpoint(MPI_Comm comm,const MeshPartition& mesh,const Config& config,std::uint64_t signature) const {
        if(config.checkpoint.empty())return;
        Checkpoint saved{clock.step,{{"scalar",accepted}},clock.time,clock.next_dt,clock.correction()};
        if(bdf) {saved.fields["previous"]=history.previous;saved.fields["time_metadata"]={history.previous_dt};}
        if(alpha) {saved.fields["rate"]=rate;saved.fields["time_metadata"]={ready?1.:0.};}
        write_checkpoint(comm,config.checkpoint,mesh,signature,saved);
    }
};

struct ScalarSeries {
    std::filesystem::path path;
    std::vector<std::pair<double,std::string>> entries;
};

struct ScalarTrial {
    double h=0,end=0,evaluation_time=0,effective_dt=0,alpha_f=1;
    bool stage=false;
    int order=1;
    std::vector<double> reference;
    LinearResult solved; ///< Stage values remain available to independent balance diagnostics.
    std::array<double,3> moments{}; ///< Physical area, FE integral, manufactured integral.
    double exact_shift=0;
    std::array<double,2> norms{};
};

struct ScalarSample {double u,dx,dy;};

template<class Exact>
void scalar_diagnostics(MPI_Comm comm,const ScalarSpace2D& space,const ScalarAssemblyPlan& plan,
                        const Exact& exact,ScalarTrial& trial,std::vector<double>& next,bool report_error) {
    double moments[3]{};
    local_stage(comm,"Scalar moments",[&] {
        for(std::size_t ci=0;ci<space.cell_count();++ci)for(const auto& p:plan.cells[ci].quadrature.points) {
            moments[0]+=p.weight;
            if(plan.nullspace) moments[2]+=p.weight*exact(p.position,trial.end).u;
            const auto dofs=space.cell_dofs(ci);
            for(std::size_t i=0;i<dofs.size();++i)moments[1]+=p.weight*p.value[i]*next[dofs[i]];
        }
    });
    MPI_Allreduce(moments,trial.moments.data(),3,MPI_DOUBLE,MPI_SUM,comm);
    if(!(trial.moments[0]>0))throw std::runtime_error("Empty scalar domain");
    // Remove the physical FE mean only in the unanchored steady problem.
    if(plan.nullspace) {
        trial.exact_shift=trial.moments[2]/trial.moments[0];
        for(auto& u:next)u-=trial.moments[1]/trial.moments[0];
    }
    if(!report_error) return;
    double norms[2]{};
    for(std::size_t ci=0;ci<space.cell_count();++ci)for(const auto& p:plan.cells[ci].quadrature.points) {
        const auto e=exact(p.position,trial.end);
        const auto dofs=space.cell_dofs(ci);
        double u=0,dx=0,dy=0;
        for(std::size_t i=0;i<dofs.size();++i) {
            const double v=next[dofs[i]];
            u+=v*p.value[i];dx+=v*p.gradient[i][0];dy+=v*p.gradient[i][1];
        }
        norms[0]+=p.weight*std::pow(u-e.u+trial.exact_shift,2);
        norms[1]+=p.weight*(std::pow(dx-e.dx,2)+std::pow(dy-e.dy,2));
    }
    MPI_Allreduce(norms,trial.norms.data(),2,MPI_DOUBLE,MPI_SUM,comm);
}

/// Evaluate/measure may only touch trial data. Only a collective linear
/// rejection retries. Accepted state, checkpoints and output are outside it.
template<class Evaluate,class Exact,class Measure,class Publish>
void run_scalar_driver(MPI_Comm comm,const ScalarSpace2D& space,const Config& config,
                       const ScalarAssemblyPlan& plan,const AlgebraLayout& layout,
                       std::uint64_t signature,std::vector<double> initial,
                       const Evaluate& evaluate,const Exact& exact,const Measure& measure,const Publish& publish) {
    const auto& mesh=space.mesh();
    const auto& c=config.scalar2d;
    ScalarState state(config,std::move(initial));
    state.restore(comm,space,config,signature);
    auto& clock=state.clock;
    ScalarSeries series{config.output,{}};
    if(!config.restart.empty())series.path=config.output.parent_path()/(config.output.stem().string()+"_restart"+std::to_string(clock.step)+".pvd");
    else series.path.replace_extension(".pvd");

    ScalarAssemblyWorkspace workspace(plan);
    std::optional<LinearSystem> system;
    ScalarTrial trial;
    std::vector<double> next(space.size()),next_rate(space.size());
    console::StepTable table(config,clock,mesh.rank);
    if(table.enabled()&&c.transient&&!clock.active(config.stop_after))
        std::cout<<"No steps requested after restart. No new output.\n";
    double previous_effective_dt=0;
    while(!c.transient||clock.active(config.stop_after)) {
        if(state.bdf&&state.history.previous_dt>0)clock.next_dt=std::min(clock.next_dt,2*state.history.previous_dt);
        const double h=clock.dt();
        trial.h=h;
        trial.end=c.transient?clock.time+h:0;
        trial.stage=state.alpha&&state.ready&&c.transient;
        const AlphaStep alpha_map(h,config.time_integration.rho_infinity,false);
        const auto derivative=time_derivative(state.bdf?TimeScheme::bdf2:TimeScheme::backward_euler,h,state.history.previous_dt);
        trial.order=trial.stage?2:derivative.order;
        trial.alpha_f=trial.stage?alpha_map.p.alpha_f:1;
        trial.effective_dt=trial.stage?alpha_map.effective_dt():derivative.effective_dt;
        trial.evaluation_time=c.transient?clock.time+trial.alpha_f*h:0;
        state.history.reference_into(state.accepted,derivative,trial.reference);
        if(trial.stage)for(std::size_t i=0;i<trial.reference.size();++i)
            trial.reference[i]=alpha_map.reference(state.accepted[i],state.rate[i]);

        if(!system)system.emplace(comm,layout);
        bool rhs_only=false;
        if(c.transient) {
            // Diffusion, geometry, capacity and support are fixed by this plan.
            // Any timed operator law invalidates reuse, even on a plateau.
            using Mode=LinearSystem::Assembly;
            const auto mode=(plan.time_robin||plan.materials.time_reaction)?Mode::refresh:
                (trial.effective_dt==previous_effective_dt?Mode::reuse:Mode::save);
            rhs_only=system->begin_assembly(mode,plan.fixed);
        }
        evaluate(trial,state.accepted,workspace,rhs_only);
        insert_scalar_assembly(*system,plan,workspace);
        if(config.inspect) {emit_scalar_plan(comm,space,config,plan,layout,trial.evaluation_time,signature);return;}
        try {
            trial.solved=system->solve(config.solver,true);
        } catch(const LinearSolveFailure& error) {
            if(!c.transient)throw;
            // A PETSc failure may leave internal locks. Discard all trial
            // objects before starting a new, smaller candidate step.
            system.reset();
            previous_effective_dt=0;
            clock.reject(error.what());
            if(table.enabled()) table.retry(error.what());
            else if(mesh.rank==0)std::cout<<"step_retry="<<clock.retries<<" time="<<clock.time<<" next_dt="<<clock.next_dt<<" reason="<<error.what()<<'\n';
            continue;
        }
        previous_effective_dt=trial.effective_dt;
        next=trial.solved.values;
        local_stage(comm,space.quadratic()?"P2 endpoint":"Scalar endpoint",[&] {
            if(state.alpha&&c.transient)for(std::size_t i=0;i<next.size();++i) {
                next_rate[i]=trial.stage?alpha_map.endpoint_rate(state.accepted[i],state.rate[i],next[i]):(next[i]-state.accepted[i])/h;
                if(trial.stage)next[i]=alpha_map.endpoint(state.accepted[i],next[i]);
                if(!std::isfinite(next[i])||!std::isfinite(next_rate[i]))throw std::runtime_error("Non-finite scalar endpoint or rate");
            }
        });
        // Keep the area check and mean constraint even on undisplayed steps.
        // Error norms require a manufactured reference. Only KV uses the
        // independent stage balance integration and its MPI reduction.
        scalar_diagnostics(comm,space,plan,exact,trial,next,!c.manufactured.empty());
        if(!config.solver.table_interval) measure(trial,workspace);

        if(c.transient) {
            clock.accept();
            if(state.bdf)state.history.commit(state.accepted,h);
            if(state.alpha)state.rate.swap(next_rate);
            state.ready=!clock.at_event();
            if(!state.ready)state.history.previous_dt=0;
        }
        state.accepted.swap(next);
        state.checkpoint(comm,mesh,config,signature);
        publish(state,trial,series);
        if(table.enabled()) {
            const auto integral=plan.nullspace?0:trial.moments[1];
            const console::Iterations its{-1,trial.solved.iterations,trial.solved.true_residual};
            if(c.manufactured.empty())
                table.row(h,its,{{"Integral",integral}});
            else table.row(h,its,
                {{"Integral",integral},{"L2 error",std::sqrt(trial.norms[0])}});
            if(!c.transient||!clock.active(config.stop_after))
                std::cout<<"Output  |  "<<output_dataset_path(config.output,mesh.ranks).string()<<'\n';
        }
        if(!c.transient)break;
    }
    if(config.inspect) {emit_scalar_plan(comm,space,config,plan,layout,clock.time,signature,false);return;}
}

} // namespace eonsim::scalar_detail
