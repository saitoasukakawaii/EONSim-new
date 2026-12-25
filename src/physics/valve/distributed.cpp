#include "eonsim/valve/distributed.hpp"
#include "eonsim/schur_solver.hpp"
#include "eonsim/time_step.hpp"
#include "../../core/collective_stage.hpp"
#include "parallel.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace eonsim::valve {
namespace {
using detail::Values;
using Index=std::vector<PetscInt>;
constexpr int absent=std::numeric_limits<int>::max();

void option(const std::string& key,const char* value) {
    PetscBool set=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,key.c_str(),&set));
    if(!set) EONSIM_PETSC(PetscOptionsSetValue(nullptr,key.c_str(),value));
}

class Backend final : public detail::Parallel {
    MPI_Comm comm;
    AlgebraLayout algebra;
    PetscOwner<::Vec,VecDestroy> rhs,delta,work,refine;
    PetscOwner<Mat,MatDestroy> matrix;
    PetscOwner<KSP,KSPDestroy> solver;
    Index global,slot,row,col;
    std::vector<std::map<int,std::size_t>> pattern;
    Values values;
    bool elastic;
    int leaflets=0;
    std::vector<int> hits;
    // Sorted owned physical rows precede ghost rows in PETSc local forms.
    // The compact kernel and the PETSc vectors need not use the same order.
    void exchange(::Vec v,InsertMode mode,ScatterMode direction) {
        EONSIM_PETSC(VecGhostUpdateBegin(v,mode,direction));
        EONSIM_PETSC(VecGhostUpdateEnd(v,mode,direction));
    }

public:
    ParallelStats stats;
    Backend(MPI_Comm c,const Parameters& p):comm(c) {
        collective::check(comm,MPI_Comm_rank(comm,&rank));
        collective::check(comm,MPI_Comm_size(comm,&size));
        collective::local_stage(comm,"valve partition",[&]{
            part=partition(p,rank,size);
            stats.local_nodes=static_cast<int>(part.global_node.size());
            elastic=!part.local.wall.empty();
            leaflets=int(part.local.tips.size());
            hits.resize(1+leaflets*(leaflets-1)/2);
        });
    }

    void layout(const std::vector<detail::Unknown>& dofs) override {
        PetscInt count=0,extent=0;
        collective::local_stage(comm,"valve DOF provenance",[&]{
            for(const auto& d:dofs) {
                if(d.key<0 || d.owner<0 || d.owner>=size) throw std::logic_error("invalid valve owner");
                if(d.owner==rank) ++count;
                extent=std::max(extent,PetscInt(d.key+1));
            }
        });
        auto& l=algebra;
        l.owned=count;
        collective::check(comm,MPI_Exscan(&count,&l.begin,1,MPIU_INT,MPI_SUM,comm));
        if(rank==0) l.begin=0;
        collective::check(comm,MPI_Allreduce(&count,&l.global,1,MPIU_INT,MPI_SUM,comm));
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&extent,1,MPIU_INT,MPI_MAX,comm));
        // Setup only. The distributed Newton loop never allgathers a solution.
        Index directory(extent,-1);
        auto next=l.begin;
        for(const auto& d:dofs) if(d.owner==rank) directory[d.key]=next++;
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,directory.data(),extent,MPIU_INT,MPI_MAX,comm));
        Index ghosts;
        l.fields["velocity"]; l.fields["pressure"];
        if(elastic) { l.fields["mesh"]; l.fields["structure"]; }
        global.resize(dofs.size());
        slot.resize(dofs.size());
        collective::local_stage(comm,"valve ghost graph",[&]{
            for(std::size_t i=0;i<dofs.size();++i) {
                const auto& d=dofs[i];
                const auto id=global[i]=directory[d.key];
                if(id<0) throw std::logic_error("missing valve representative");
                if(d.owner!=rank) {
                    slot[i]=count+ghosts.size();
                    ghosts.push_back(id);
                    continue;
                }
                slot[i]=id-l.begin;
                l.local_to_global.push_back(id);
                // Free shell velocities participate in the velocity inverse:
                // each traction constraint acts on both fluid and shell.
                const char* block=(d.field==detail::traction || d.field==detail::pressure)?"pressure":
                    d.field==detail::wall?"structure":d.field==detail::mesh?"mesh":"velocity";
                l.fields[block].push_back(id);
            }
        });
        l.local_to_global.insert(l.local_to_global.end(),ghosts.begin(),ghosts.end());
        stats.owned=count;
        stats.global=l.global;
        EONSIM_PETSC(VecCreateGhost(comm,count,l.global,ghosts.size(),ghosts.data(),rhs.put()));
        EONSIM_PETSC(VecDuplicate(rhs.get(),delta.put()));
        EONSIM_PETSC(VecDuplicate(rhs.get(),work.put()));
        EONSIM_PETSC(VecDuplicate(rhs.get(),refine.put()));
    }

    void trial(const std::function<void()>& f) override {
        collective::trial_stage<StepRejected>(comm,"valve assembly",[&]{
            try { f(); }
            catch(const std::domain_error& e) { throw StepRejected(e.what()); }
        });
    }

    std::vector<unsigned char> select(const std::vector<int>& candidates) override {
        if(candidates.empty()) return {};
        std::vector<int> ids(candidates.size());
        collective::check(comm,MPI_Allreduce(candidates.data(),ids.data(),int(ids.size()),MPI_INT,MPI_MIN,comm));
        std::vector<unsigned char> mask(ids.size());
        for(std::size_t k=0;k<ids.size();++k) {
            if(ids[k]==absent) throw StepRejected("immersed point outside distributed mesh");
            mask[k]=ids[k]==candidates[k];
        }
        return mask;
    }

    double minimum_step(double local) override {
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&local,1,MPI_DOUBLE,MPI_MIN,comm));
        return local;
    }

    GapFlux measure_gaps(const Anatomy& m,const State& s,int resolution) override {
        GapFlux q;
        std::vector<double> area;
        collective::local_stage(comm,"valve gap control surface",[&]{q=gap_flux(m,s,resolution,&area);});
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,area.data(),int(area.size()),
                                              MPI_DOUBLE,MPI_SUM,comm));
        for(double v:area) if(!(std::abs(v-1.)<1.e-9))
            throw std::runtime_error("gap flux: distributed coverage");
        double sums[]={q.outer.area,q.outer.net,q.outer.absolute,q.center.area,q.center.net,q.center.absolute};
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,sums,6,MPI_DOUBLE,MPI_SUM,comm));
        return {{sums[0],sums[1],sums[2]},{sums[3],sums[4],sums[5]}};
    }

    void finish(const Values& r, Diagnostics& d) override {
        ::Vec local=nullptr;
        PetscScalar* a=nullptr;
        EONSIM_PETSC(VecGhostGetLocalForm(rhs.get(),&local));
        EONSIM_PETSC(VecGetArrayWrite(local,&a));
        for(std::size_t i=0;i<slot.size();++i) a[slot[i]]=-r[i];
        EONSIM_PETSC(VecRestoreArrayWrite(local,&a));
        EONSIM_PETSC(VecGhostRestoreLocalForm(rhs.get(),&local));
        exchange(rhs.get(),ADD_VALUES,SCATTER_REVERSE);
        EONSIM_PETSC(VecNorm(rhs.get(),NORM_INFINITY,&d.residual));
        auto& g=d.ib;
        if(!g.coverage.empty()) {
            collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,g.coverage.data(),int(g.coverage.size()),
                                                 MPI_DOUBLE,MPI_SUM,comm));
            for(double w:g.coverage) if(!(std::abs(w-1.)<1.e-9))
                throw StepRejected("immersed: distributed intersection coverage");
        }
        double sums[]={d.flow_in,d.flow_out,d.volume_rate,d.mesh_flux,g.area,
                       g.area*g.slip*g.slip,g.power,g.flux,g.abs_flux,g.constraint_power,
                       d.energy,d.contact.energy,g.moment_power};
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,sums,13,MPI_DOUBLE,MPI_SUM,comm));
        d.flow_in=sums[0]; d.flow_out=sums[1]; d.volume_rate=sums[2]; d.mesh_flux=sums[3];
        g.area=sums[4]; g.slip=std::sqrt(sums[5]/g.area); g.power=sums[6];
        g.flux=sums[7]; g.abs_flux=sums[8]; g.constraint_power=sums[9];
        d.energy=sums[10]; d.contact.energy=sums[11]; g.moment_power=sums[12];
        // One flag per unordered leaflet pair, even if many ranks contribute
        // triangle pairs. Generated patches have consecutive IDs from zero.
        std::fill(hits.begin(),hits.end(),0);
        hits[0]=d.contact.active;
        int index=1;
        for(int j=1;j<leaflets;++j) for(int i=0;i<j;++i)
            hits[index++]=d.contact.pairs.count({i,j});
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,hits.data(),int(hits.size()),MPI_INT,MPI_SUM,comm));
        d.contact.active=hits[0];
        index=1;
        for(int j=1;j<leaflets;++j) for(int i=0;i<j;++i)
            if(hits[index++]) d.contact.pairs.insert({i,j});
        double peaks[]={d.wall_motion,-d.min_volume_ratio,d.contact.penetration};
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,peaks,3,MPI_DOUBLE,MPI_MAX,comm));
        d.contact.penetration=peaks[2];
        d.wall_motion=peaks[0]; d.min_volume_ratio=-peaks[1];
        if(!std::isfinite(d.residual) || !(g.area>0)) throw StepRejected("invalid distributed residual");
    }

    Values correct(const detail::Rows& K) override {
        // Keep the union of previously touched slots. Explicitly clear
        // inactive contact and former hosts even when the graph is reused.
        const auto previous=row.size();
        if(pattern.empty()) pattern.resize(K.size());
        values.assign(previous,0.);
        for(std::size_t i=0;i<K.size();++i) {
            auto write=[&](int j,double v) {
                auto [where,inserted]=pattern[i].emplace(j,row.size());
                if(inserted) {
                    row.push_back(global[i]);
                    col.push_back(global[j]);
                    values.push_back(0.);
                }
                values[where->second]=v;
            };
            if(slot[i]<algebra.owned && !K[i].count(int(i))) write(int(i),0.);
            for(const auto& [j,v]:K[i]) write(j,v);
        }
        int rebuild=!matrix.get() || previous!=row.size();
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&rebuild,1,MPI_INT,MPI_MAX,comm));
        if(rebuild) {
            // Moving quadrature and contact can create new cross-rank entries.
            // PETSc may overwrite the input COO coordinates. Retain originals.
            Index irow=row,icol=col;
            solver={};
            matrix={};
            EONSIM_PETSC(MatCreate(comm,matrix.put()));
            EONSIM_PETSC(MatSetSizes(matrix.get(),algebra.owned,algebra.owned,algebra.global,algebra.global));
            EONSIM_PETSC(MatSetType(matrix.get(),MATAIJ));
            EONSIM_PETSC(MatSetPreallocationCOO(matrix.get(),irow.size(),irow.data(),icol.data()));
            ++stats.graph_builds;
        }
        EONSIM_PETSC(MatSetValuesCOO(matrix.get(),values.data(),INSERT_VALUES));
        if(!solver.get()) {
            EONSIM_PETSC(KSPCreate(comm,solver.put()));
            auto ksp=solver.get();
            EONSIM_PETSC(KSPSetOptionsPrefix(ksp,"valve_"));
            EONSIM_PETSC(KSPSetType(ksp,KSPFGMRES));
            EONSIM_PETSC(KSPGMRESSetRestart(ksp,160));
            EONSIM_PETSC(KSPGMRESSetCGSRefinementType(ksp,KSP_GMRES_CGS_REFINE_ALWAYS));
            EONSIM_PETSC(KSPSetTolerances(ksp,1.e-9,1.e-18,PETSC_DEFAULT,600));
            // Use EONSim's native Schur hierarchy and its named PETSc overrides.
            // The small mixed pressure/traction block is indefinite; use patch
            // factorizations rather than assuming that it is an SPD Laplacian.
            const std::string flow=elastic?"-valve_fieldsplit_flow_":"-valve_";
            for(auto name:{flow+"fieldsplit_velocity_",flow+"fieldsplit_pressure_",
                           std::string("-valve_fieldsplit_structure_"),std::string("-valve_fieldsplit_mesh_")}) {
                if(!elastic && name!=flow+"fieldsplit_velocity_" && name!=flow+"fieldsplit_pressure_") continue;
                option(name+"pc_type",size==1?"lu":"bjacobi");
                if(size>1) option(name+"sub_pc_type","lu");
            }
            configure_schur_solver(comm,ksp,algebra,matrix.get());
        } else {
            // Reuse the symbolic split, never the old numerical factors.
            EONSIM_PETSC(KSPSetOperators(solver.get(),matrix.get(),matrix.get()));
        }
        auto ksp=solver.get();
        // The Hessenberg estimate alone can be optimistic as the contact
        // active set changes. Correct the actual defect in the same KSP.
        double bnorm=0,error=0;
        EONSIM_PETSC(VecNorm(rhs.get(),NORM_2,&bnorm));
        for(int pass=0;;++pass) {
            EONSIM_PETSC(KSPSolve(ksp,pass?work.get():rhs.get(),pass?refine.get():delta.get()));
            KSPConvergedReason reason;
            PetscInt its;
            EONSIM_PETSC(KSPGetConvergedReason(ksp,&reason));
            EONSIM_PETSC(KSPGetIterationNumber(ksp,&its));
            stats.linear_iterations+=its;
            if(reason<=0) throw LinearSolveFailure("valve FGMRES failed, reason "+std::to_string(reason));
            if(pass) EONSIM_PETSC(VecAXPY(delta.get(),1.,refine.get()));
            EONSIM_PETSC(MatMult(matrix.get(),delta.get(),work.get()));
            EONSIM_PETSC(VecAYPX(work.get(),-1.,rhs.get()));
            EONSIM_PETSC(VecNorm(work.get(),NORM_2,&error));
            if(std::isfinite(error) && error<=std::max(2.e-18,2.e-8*bnorm)) break;
            if(pass==2 || !std::isfinite(error))
                throw LinearSolveFailure("valve: true linear residual outside tolerance");
        }
        stats.worst_linear_relative_residual=std::max(stats.worst_linear_relative_residual,error/bnorm);
        exchange(delta.get(),INSERT_VALUES,SCATTER_FORWARD);
        ::Vec local=nullptr;
        const PetscScalar* a=nullptr;
        Values dy(slot.size());
        EONSIM_PETSC(VecGhostGetLocalForm(delta.get(),&local));
        EONSIM_PETSC(VecGetArrayRead(local,&a));
        for(std::size_t i=0;i<slot.size();++i) dy[i]=a[slot[i]];
        EONSIM_PETSC(VecRestoreArrayRead(local,&a));
        EONSIM_PETSC(VecGhostRestoreLocalForm(delta.get(),&local));
        return dy;
    }
};

} // namespace

ParallelStats solve_distributed(MPI_Comm comm,const Parameters& p,int steps,const Observer& output,int stride,const Monitor& monitor) {
    Backend backend(comm,p);
    const auto& part=backend.part;
    const int rank=backend.rank;
    int mode[]={int(bool(output)),stride,int(bool(monitor))};
    collective::check(comm,MPI_Bcast(mode,3,MPI_INT,0,comm));
    if(mode[0] && mode[1]<1) throw std::invalid_argument("valve: invalid output stride");
    Observer observe;
    std::vector<int> counts(backend.size),offsets(backend.size);
    std::vector<int> owned;
    Anatomy full;
    Values send,receive;
    if(mode[0]) {
        // Only the observer needs a complete accepted volume. Within each rank
        // the partition stores volume nodes in increasing global order.
        for(int r:part.owner) counts[r]+=7;
        std::partial_sum(counts.begin(),counts.end()-1,offsets.begin()+1);
        for(int i=0;i<int(part.global_node.size());++i)
            if(part.owner[part.global_node[i]]==rank) owned.push_back(i);
        send.resize(7*owned.size());
        if(rank==0) {
            full=anatomy(p);
            receive.resize(7*full.grid.size());
        }
    }
    if(mode[0] || mode[2]) {
        observe=[&](int k,const Anatomy& m,const State& state,const Diagnostics& d){
            const bool frame=mode[0] && (!(k%mode[1]) || k==steps);
            if(!frame && !mode[2]) return;
            // Reduce signed moments before measuring their absolute peaks.
            // This output-only diagnostic never enters a Newton iteration.
            Diagnostics global_d=d;
            auto& moments=global_d.ib.normal_moments;
            collective::check(comm,MPI_Reduce(d.ib.normal_moments.data(),moments.data(),
                int(moments.size()),MPI_DOUBLE,MPI_SUM,0,comm));
            if(mode[2]) collective::local_stage(comm,"valve diagnostics",[&]{
                if(rank==0) monitor(k,state.time,global_d);
            });
            if(!frame) return;
            ++backend.stats.frames;
            int q=0;
            for(int i:owned) {
                for(double v:state.velocity[i]) send[q++]=v;
                for(double x:state.displacement[i]) send[q++]=x;
                send[q++]=i<m.nf?state.pressure[i]:0.;
            }
            collective::check(comm,MPI_Gatherv(send.data(),int(send.size()),MPI_DOUBLE,
                receive.data(),counts.data(),offsets.data(),MPI_DOUBLE,0,comm));
            collective::local_stage(comm,"valve output",[&]{
                if(rank!=0) return;
                State global{state.time,Points(full.grid.size()),Points(full.grid.size()),
                             state.x,state.v,Values(full.nf)};
                auto cursor=offsets;
                for(int i=0;i<int(full.grid.size());++i) {
                    int& j=cursor[part.owner[i]];
                    for(double& v:global.velocity[i]) v=receive[j++];
                    for(double& x:global.displacement[i]) x=receive[j++];
                    if(i<full.nf) global.pressure[i]=receive[j];
                    ++j;
                }
                output(k,full,global,global_d);
            });
        };
    }
    detail::integrate(p,steps,observe,&backend);
    return backend.stats;
}
} // namespace eonsim::valve
