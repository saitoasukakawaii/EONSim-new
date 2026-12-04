#include "adaptive_pc.hpp"
#include "eonsim/nonlinear_system.hpp"
#include "eonsim/time_step.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace eonsim::nonlinear_detail {
void AdaptivePcState::initialize(MPI_Comm comm,Mat matrix,bool eligible,KSP solver) {
        PetscBool requested=PETSC_FALSE;
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nonlinear_adaptive_pc",&requested,nullptr));
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-nonlinear_pc_max_reuse",&maximum_reuse,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-nonlinear_pc_change_tolerance",&change_tolerance,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-nonlinear_pc_iteration_growth",&iteration_growth,nullptr));
        KSPType type=nullptr; EONSIM_PETSC(KSPGetType(solver,&type));
        const double settings[]={static_cast<double>(requested),static_cast<double>(maximum_reuse),
            change_tolerance,iteration_growth};
        double low[4]{},high[4]{};
        MPI_Allreduce(settings,low,4,MPI_DOUBLE,MPI_MIN,comm);
        MPI_Allreduce(settings,high,4,MPI_DOUBLE,MPI_MAX,comm);
        bool valid=std::equal(low,low+4,high)&&maximum_reuse>=1&&maximum_reuse<=1000&&
            std::isfinite(change_tolerance)&&change_tolerance>0&&change_tolerance<=1&&
            std::isfinite(iteration_growth)&&iteration_growth>=1;
        valid=valid&&(!requested||(eligible&&type&&
            (std::strcmp(type,KSPFGMRES)==0||std::strcmp(type,KSPPIPEFGMRES)==0)));
        int bad=!valid,any=0; MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm);
        if(any) throw std::runtime_error("Adaptive PC requires default Newton, fresh Jacobians, flexible GMRES, no manual PC lag/reuse/EW, and identical valid policy options");
        enabled=requested;
        if(enabled) {
            EONSIM_PETSC(MatCreateVecs(matrix,diagonal.put(),nullptr));
            EONSIM_PETSC(VecDuplicate(diagonal.get(),row_sum.put()));
        }
    }

void AdaptivePcState::begin_solve(const std::vector<double>& context) {
        rebuilds=reuses=drift_rebuilds=age_rebuilds=iteration_rebuilds=context_rebuilds=0;
        monitor_seconds=0; pending=false; failed_reuse=false;
        if(!enabled) return;
        // Without a physical time-coefficient token only intra-solve reuse is
        // permitted. A new caller cannot accidentally reuse unknown history.
        if(context.empty()||context!=time_context) {
            force=true;
            context_trigger=ready;
        }
        time_context=context;
    }

bool AdaptivePcState::decide(Mat matrix) {
        const auto start=std::chrono::steady_clock::now();
        EONSIM_PETSC(MatGetDiagonal(matrix,diagonal.get()));
        EONSIM_PETSC(MatGetRowSumAbs(matrix,row_sum.get()));
        PetscInt local_size=0; EONSIM_PETSC(VecGetLocalSize(diagonal.get(),&local_size));
        const PetscScalar *diag=nullptr,*rows=nullptr;
        EONSIM_PETSC(VecGetArrayRead(diagonal.get(),&diag));
        EONSIM_PETSC(VecGetArrayRead(row_sum.get(),&rows));
        double drift=0;
        if(ready) for(PetscInt i=0;i<local_size;++i) {
            const auto relative=[](double value,double reference,double scale) {
                if(!std::isfinite(value)||!std::isfinite(reference)) return std::numeric_limits<double>::infinity();
                if(!std::isfinite(scale)) return std::numeric_limits<double>::infinity();
                return scale>0?std::abs(value/scale-reference/scale):0.;
            };
            // Stabilized pressure diagonals may be tiny compared with the
            // velocity-pressure couplings in the same row. Normalize both
            // samples by that row's absolute sum, not by a near-zero diagonal;
            // unrelated physical fields still never share one global scale.
            const double scale=std::max(std::abs(rows[i]),std::abs(reference_row_sum[i]));
            drift=std::max({drift,relative(diag[i],reference_diagonal[i],scale),
                           relative(rows[i],reference_row_sum[i],scale)});
        }
        double local[]={drift,static_cast<double>(!ready||force||age>=maximum_reuse||iteration_trigger)},global[2]{};
        MPI_Allreduce(local,global,2,MPI_DOUBLE,MPI_MAX,PetscObjectComm(reinterpret_cast<PetscObject>(matrix)));
        const bool rebuild=global[1]!=0||global[0]>change_tolerance;
        if(rebuild) {
            reference_diagonal.resize(local_size); reference_row_sum.resize(local_size);
            for(PetscInt i=0;i<local_size;++i) {
                reference_diagonal[i]=diag[i]; reference_row_sum[i]=rows[i];
            }
            if(ready&&global[0]>change_tolerance) ++drift_rebuilds;
            if(ready&&age>=maximum_reuse) ++age_rebuilds;
            if(iteration_trigger) ++iteration_rebuilds;
            if(context_trigger) ++context_rebuilds;
            ++rebuilds;
            age=0; force=false; iteration_trigger=false; context_trigger=false;
        } else ++reuses;
        EONSIM_PETSC(VecRestoreArrayRead(row_sum.get(),&rows));
        EONSIM_PETSC(VecRestoreArrayRead(diagonal.get(),&diag));
        pending=true; pending_rebuild=rebuild;
        monitor_seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        return rebuild;
    }

PetscErrorCode AdaptivePcState::complete(KSP solver) {
        if(!enabled||!pending) return PETSC_SUCCESS;
        KSPConvergedReason reason; PetscInt iterations=0;
        PetscCall(KSPGetConvergedReason(solver,&reason));
        PetscCall(KSPGetIterationNumber(solver,&iterations));
        pending=false;
        failed_reuse=!pending_rebuild&&reason==KSP_DIVERGED_ITS;
        if(reason<=0) { ready=false; force=true; return PETSC_SUCCESS; }
        ready=true;
        if(pending_rebuild) reference_iterations=iterations;
        else {
            ++age;
            const double threshold=std::max(static_cast<double>(reference_iterations+2),
                                             iteration_growth*reference_iterations);
            if(iterations>threshold) iteration_trigger=true;
        }
        return PETSC_SUCCESS;
    }

} // namespace eonsim::nonlinear_detail
