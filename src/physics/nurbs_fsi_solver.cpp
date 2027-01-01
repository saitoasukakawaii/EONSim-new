#include "eonsim/nurbs_fsi_solver.hpp"
#include "eonsim/time_step.hpp"
#include "nurbs_tensor_pc.hpp"
#include "nurbs_rcr.hpp"
#include "../core/collective_stage.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace eonsim::iga {
namespace {
void gather(const LocalFsiPatch& pair,const std::vector<double>& x,std::vector<double>& values) {
    values.resize(pair.local.size());
    for(std::size_t i=0;i<values.size();++i) values[i]=x[pair.local[i]];
}
}

const LowOrderPattern& FsiSolver::sparse_pattern(std::size_t k) const {
    return greville_.empty()?patterns_[k]:greville_[k].pattern();
}

FsiSolver::FsiSolver(MPI_Comm comm,AlgebraLayout layout,std::vector<LocalFsiPatch> patches,
                     FsiPreconditioner preconditioner)
    :comm_(comm),patches_(std::move(patches))
{
    // Sparse modes use different collective COO graphs. Agree on the
    // operator before registration, even on ranks with no patch pairs.
    const bool transformed=preconditioner==FsiPreconditioner::greville;
    const bool blocks=preconditioner==FsiPreconditioner::block_mg;
    const bool tensor=blocks||preconditioner==FsiPreconditioner::tensor;
    const bool sparse=transformed||tensor||preconditioner==FsiPreconditioner::low_order;
    vector_jacobi_=preconditioner==FsiPreconditioner::vector_jacobi;
    int mode=0;
    switch(preconditioner) {
        case FsiPreconditioner::low_order: mode=1; break;
        case FsiPreconditioner::diagonal: mode=2; break;
        case FsiPreconditioner::greville: mode=4; break;
        case FsiPreconditioner::tensor: mode=8; break;
        case FsiPreconditioner::vector_jacobi: mode=16; break;
        case FsiPreconditioner::block_mg: mode=32; break;
        default: mode=64;
    }
    int modes=0;
    collective::check(comm,MPI_Allreduce(&mode,&modes,1,MPI_INT,MPI_BOR,comm));
    if(modes>=64 || (modes & (modes-1)))
        throw std::runtime_error("NURBS FSI preconditioner must be valid and identical on every rank");
    std::vector<PetscInt> coo_rows,coo_columns;

    // Check the owner offsets before creating VecGhost. An invalid map on
    // just one rank must not leave other ranks waiting in PETSc setup.
    int rank=0;
    collective::check(comm,MPI_Comm_rank(comm,&rank));
    PetscInt begin=0;
    collective::check(comm,MPI_Exscan(&layout.owned,&begin,1,MPIU_INT,MPI_SUM,comm));
    if(rank==0) begin=0;
    collective::local_stage(comm,"NURBS FSI connectivity",[&] {
        const auto& global=layout.local_to_global;
        if(layout.global<=0||layout.begin!=begin||begin<0||layout.owned<0||
           layout.owned>layout.global-begin||global.size()<static_cast<std::size_t>(layout.owned))
            throw std::invalid_argument("Invalid NURBS FSI ownership range");
        for(std::size_t i=0;i<global.size();++i) {
            const auto row=global[i];
            if(row<0||row>=layout.global||
               (i<static_cast<std::size_t>(layout.owned)?row!=begin+static_cast<PetscInt>(i):
                (row>=begin&&row<begin+layout.owned)))
                throw std::invalid_argument("Expected contiguous owners followed by ghost rows");
        }
        owned_=layout.owned;
        rows_.resize(patches_.size());
        for(std::size_t k=0;k<patches_.size();++k) {
            const auto& pair=patches_[k];
            if(pair.local.size()!=pair.patch.size()||
               pair.local.size()>static_cast<std::size_t>(std::numeric_limits<PetscInt>::max()))
                throw std::invalid_argument("NURBS FSI patch map size mismatch");
            auto& rows=rows_[k];
            rows.reserve(pair.local.size());
            for(const auto slot:pair.local) {
                if(slot<0||static_cast<std::size_t>(slot)>=global.size())
                    throw std::invalid_argument("NURBS FSI patch slot outside owned+ghost layout");
                rows.push_back(global[slot]);
            }
        }
        layout.diagonal.assign(layout.owned,sparse||vector_jacobi_?0:1);
        layout.off_diagonal.assign(layout.owned,0);
        if(!sparse) return;

        // Preserve duplicates between patches. PETSc sums them at the row
        // owner, including columns that the owner does not have as ghosts.
        std::size_t count=0;
        if(transformed) greville_.reserve(patches_.size());
        else patterns_.reserve(patches_.size());
        for(std::size_t k=0;k<patches_.size();++k) {
            const auto& pair=patches_[k];
            if(transformed) greville_.emplace_back(pair.patch);
            else patterns_.push_back(pair.patch.low_order_pattern());
            const auto& graph=sparse_pattern(k);
            if(graph.offsets.size()!=pair.local.size()+1||graph.offsets.front()!=0||
               graph.offsets.back()!=graph.columns.size()||!std::is_sorted(graph.offsets.begin(),graph.offsets.end()))
                throw std::runtime_error("Invalid NURBS FSI sparse CSR offsets");
            if(graph.columns.size()>coo_rows.max_size()-count)
                throw std::length_error("NURBS FSI COO size overflow");
            count+=graph.columns.size();
        }
        coo_rows.reserve(count);
        coo_columns.reserve(count);
        for(std::size_t k=0;k<patches_.size();++k) {
            const auto& graph=sparse_pattern(k);
            const auto& rows=rows_[k];
            for(std::size_t i=0;i<rows.size();++i)
                for(auto j=graph.offsets[i];j<graph.offsets[i+1];++j) {
                    coo_rows.push_back(rows[i]);
                    coo_columns.push_back(rows.at(graph.columns[j]));
                }
        }
    });
    using Storage=NonlinearSystem::Storage;
    system_=std::make_unique<NonlinearSystem>(comm,layout,PetscOwner<Mat,MatDestroy>{},
        vector_jacobi_?Storage::vector_jacobi:Storage::assembled);
    if(sparse) system_->set_jacobian_coo(coo_rows,coo_columns);
    if(tensor) {
        tensor_=std::make_shared<detail::TensorPc>(comm,layout,patches_,rows_,blocks);
        system_->set_matrix_free_pc_wrapper([state=tensor_](KSP solver){state->install(solver);});
    }
    local_to_global_=std::move(layout.local_to_global);
}

FsiStepResult FsiSolver::solve(const FsiParameters& parameters,const std::vector<FsiHistory>& accepted,
        const SolverConfig& config,const std::vector<double>& initial,
        const std::vector<PetscInt>& constraints,const std::vector<double>& prescribed,
        const std::vector<double>& owned_load,const std::vector<LocalFsiRcr>& ports)
{
    std::vector<double> load,local,frozen_state;
    std::vector<FsiLinearization> frozen;
    const bool measure=parameters.lagged_flow.has_value();
    double metric=0.;
    collective::local_stage(comm_,"NURBS FSI step inputs",[&] {
        metric=parameters.metric_time_step();
        if(accepted.size()!=patches_.size()||(!owned_load.empty()&&owned_load.size()!=static_cast<std::size_t>(owned_)))
            throw std::invalid_argument("NURBS FSI history count or owner load size mismatch");
        load.reserve(owned_load.size());
        for(double value:owned_load) {
            if(!std::isfinite(value)) throw std::invalid_argument("Nonfinite NURBS FSI load");
            load.push_back(-value);
        }
        frozen.reserve(patches_.size());
    });

    // Include empty ranks. All must enter the same post-solve reduction and
    // freeze the same time scales, including the steady limit h = infinity.
    const double mode=measure?1.:0.;
    double bounds[]={mode,-mode,metric,-metric,parameters.dt,-parameters.dt};
    collective::check(comm_,MPI_Allreduce(MPI_IN_PLACE,bounds,6,MPI_DOUBLE,MPI_MAX,comm_));
    if(bounds[0]!=-bounds[1] || bounds[2]!=-bounds[3] || bounds[4]!=-bounds[5])
        throw std::invalid_argument("Inconsistent NURBS time scales or flow mode across ranks");

    std::vector<int> tags;
    auto outlets=detail::fixed_outlets(comm_,local_to_global_,ports,parameters.dt,&tags);
    if(tensor_) tensor_->begin_step(parameters.dt,constraints,prescribed,tags,outlets);
    NonlinearAssemblyPhases phases;
    phases.prepare_jacobian_action=[&](const std::vector<double>& x) {
        // A P refresh may already have built these coefficients. A lagged
        // P must never freeze J at the previous Newton point.
        if(frozen.size()==patches_.size()&&frozen_state==x) return;
        frozen.clear();
        for(std::size_t k=0;k<patches_.size();++k) {
            gather(patches_[k],x,local);
            frozen.push_back(patches_[k].patch.linearize(parameters,accepted[k],local));
        }
        frozen_state=x;
    };
    phases.jacobian_action=[&](const std::vector<double>&,const std::vector<double>& dx,Vec y) {
        for(std::size_t k=0;k<patches_.size();++k) {
            gather(patches_[k],dx,local);
            const auto values=frozen[k].apply(local);
            const auto& rows=rows_[k];
            EONSIM_PETSC(VecSetValues(y,static_cast<PetscInt>(rows.size()),rows.data(),values.data(),ADD_VALUES));
        }
        for(auto& outlet:outlets) outlet.add(dx,y,true);
    };
    const auto assemble=[&](const std::vector<double>& x,Vec r,Mat p,Vec diagonal=nullptr) {
        if(p||diagonal) phases.prepare_jacobian_action(x);
        auto* coo=p?system_->jacobian_coo_values():nullptr;
        for(std::size_t k=0;k<patches_.size();++k) {
            const auto& rows=rows_[k];
            const auto insert=[&](const std::vector<double>& values) {
                EONSIM_PETSC(VecSetValues(r,static_cast<PetscInt>(rows.size()),rows.data(),values.data(),ADD_VALUES));
            };
            if(p||diagonal) insert(frozen[k].residual());
            else {
                gather(patches_[k],x,local);
                insert(patches_[k].patch.residual(parameters,accepted[k],local));
            }
            if(p&&(!patterns_.empty()||!greville_.empty())) {
                // Only refresh P here. The shell may prepare several new J
                // states before the next P update. The driver owns the
                // zeroed constraint slots after all patch contributions.
                const auto& graph=sparse_pattern(k);
                const auto entries=greville_.empty()?frozen[k].low_order_values(graph):
                                                     greville_[k].values(frozen[k]);
                if(!coo||entries.size()!=graph.columns.size())
                    throw std::runtime_error("NURBS FSI sparse COO buffer mismatch");
                coo=std::copy(entries.begin(),entries.end(),coo);
            } else if(diagonal) {
                // Same field scaling as the AIJ diagonal, not the diagonal of J.
                EONSIM_PETSC(VecSetValues(diagonal,static_cast<PetscInt>(rows.size()),rows.data(),
                                          frozen[k].diagonal().data(),ADD_VALUES));
            } else if(p) {
                const auto& scale=frozen[k].diagonal();
                for(std::size_t i=0;i<rows.size();++i)
                    EONSIM_PETSC(MatSetValue(p,rows[i],rows[i],scale[i],ADD_VALUES));
            }
        }
        for(auto& outlet:outlets) outlet.add(x,r,false);
        if(!load.empty())
            EONSIM_PETSC(VecSetValues(r,static_cast<PetscInt>(load.size()),local_to_global_.data(),load.data(),ADD_VALUES));
    };

    if(vector_jacobi_) phases.residual_and_diagonal=[&](const auto& x,Vec r,Vec diagonal) {
        assemble(x,r,nullptr,diagonal);
    };
    FsiStepResult result;
    result.nonlinear=system_->solve(config,initial,constraints,prescribed,assemble,phases);
    if(tensor_) tensor_->report(result);
    double integrals[2]={};
    collective::trial_stage<StepRejected>(comm_,"NURBS FSI accepted state",[&] {
        for(const auto& outlet:outlets) result.next_ports.push_back(outlet.observe(result.nonlinear.values));
        result.next.reserve(patches_.size());
        for(std::size_t k=0;k<patches_.size();++k) {
            gather(patches_[k],result.nonlinear.values,local);
            FsiFlowNorms part;
            result.next.push_back(patches_[k].patch.advance(parameters,accepted[k],local,measure?&part:nullptr));
            integrals[0]+=part.acceleration2;
            integrals[1]+=part.relative2;
        }
    });
    if(measure) {
        collective::check(comm_,MPI_Allreduce(MPI_IN_PLACE,integrals,2,MPI_DOUBLE,MPI_SUM,comm_));
        if(!std::isfinite(integrals[0])||!std::isfinite(integrals[1]))
            throw StepRejected("Global ALE flow integral overflow");
        result.next_flow=FsiFlowNorms{integrals[0],integrals[1]};
    }
    return result;
}

} // namespace eonsim::iga
