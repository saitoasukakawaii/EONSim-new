#include "eonsim/nurbs_fsi_solver.hpp"
#include "eonsim/time_step.hpp"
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

FsiSolver::FsiSolver(MPI_Comm comm,AlgebraLayout layout,std::vector<LocalFsiPatch> patches)
    :comm_(comm),patches_(std::move(patches))
{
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
        owned_rows_.assign(global.begin(),global.begin()+layout.owned);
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
        layout.diagonal.assign(layout.owned,1);
        layout.off_diagonal.assign(layout.owned,0);
    });
    system_=std::make_unique<NonlinearSystem>(comm,layout);
}

FsiStepResult FsiSolver::solve(const FsiParameters& parameters,const std::vector<FsiHistory>& accepted,
        const SolverConfig& config,const std::vector<double>& initial,
        const std::vector<PetscInt>& constraints,const std::vector<double>& prescribed,
        const std::vector<double>& owned_load)
{
    std::vector<double> load,local,frozen_state;
    std::vector<FsiLinearization> frozen;
    collective::local_stage(comm_,"NURBS FSI step inputs",[&] {
        if(accepted.size()!=patches_.size()||(!owned_load.empty()&&owned_load.size()!=owned_rows_.size()))
            throw std::invalid_argument("NURBS FSI history count or owner load size mismatch");
        load.reserve(owned_load.size());
        for(double value:owned_load) {
            if(!std::isfinite(value)) throw std::invalid_argument("Nonfinite NURBS FSI load");
            load.push_back(-value);
        }
        frozen.reserve(patches_.size());
    });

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
    };
    const auto assemble=[&](const std::vector<double>& x,Vec r,Mat p) {
        if(p) phases.prepare_jacobian_action(x);
        for(std::size_t k=0;k<patches_.size();++k) {
            const auto& rows=rows_[k];
            const auto insert=[&](const std::vector<double>& values) {
                EONSIM_PETSC(VecSetValues(r,static_cast<PetscInt>(rows.size()),rows.data(),values.data(),ADD_VALUES));
            };
            if(p) insert(frozen[k].residual());
            else {
                gather(patches_[k],x,local);
                insert(patches_[k].patch.residual(parameters,accepted[k],local));
            }
            if(p) {
                const auto& scale=frozen[k].diagonal();
                for(std::size_t i=0;i<rows.size();++i)
                    EONSIM_PETSC(MatSetValue(p,rows[i],rows[i],scale[i],ADD_VALUES));
            }
        }
        if(!load.empty())
            EONSIM_PETSC(VecSetValues(r,static_cast<PetscInt>(load.size()),owned_rows_.data(),load.data(),ADD_VALUES));
    };

    FsiStepResult result;
    result.nonlinear=system_->solve(config,initial,constraints,prescribed,assemble,phases);
    collective::trial_stage<StepRejected>(comm_,"NURBS FSI accepted state",[&] {
        result.next.reserve(patches_.size());
        for(std::size_t k=0;k<patches_.size();++k) {
            gather(patches_[k],result.nonlinear.values,local);
            result.next.push_back(patches_[k].patch.advance(parameters,accepted[k],local));
        }
    });
    return result;
}

} // namespace eonsim::iga
