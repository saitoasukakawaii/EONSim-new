#include "adaptive_pc.hpp"
#include "../../core/collective_stage.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <limits>
#include <stdexcept>

namespace eonsim::nonlinear_detail {
namespace {
// The diagonal block uses the same local numbering for rows and columns.
// For MPIAIJ keep the two sums separate, matching PETSc's abs(A) row sum
// plus abs(B) row sum, including the order at a drift threshold.
template<bool Diagonal>
PetscErrorCode sample_block(Mat block,AdaptivePcState& pc) {
    PetscObjectId id=0;
    PetscObjectState graph=0;
    if constexpr(Diagonal) {
        PetscCall(PetscObjectGetId(reinterpret_cast<PetscObject>(block),&id));
        PetscCall(MatGetNonzeroState(block,&graph));
    }
    const bool locate=Diagonal&&(graph!=pc.diagonal_graph||id!=pc.diagonal_id);
    const PetscInt *offsets=nullptr,*columns=nullptr;
    PetscInt rows=0;
    PetscBool done=PETSC_FALSE;
    PetscCall(MatGetRowIJ(block,0,PETSC_FALSE,PETSC_FALSE,&rows,&offsets,&columns,&done));
    if(!done)return PETSC_ERR_SUP;
    const PetscScalar* values=nullptr;
    // No allocation or throwing calls while either array is borrowed.
    PetscErrorCode error=static_cast<std::size_t>(rows)==pc.current_row_sum.size()?
        MatSeqAIJGetArrayRead(block,&values):PETSC_ERR_ARG_SIZ;
    if(!error) {
        for(PetscInt i=0;i<rows;++i) {
            const PetscInt begin=offsets[i],end=offsets[i+1];
            double sum=0;
            for(PetscInt p=begin;p<end;++p) sum+=std::abs(values[p]);
            if constexpr(Diagonal) {
                if(locate) {
                    PetscInt p=begin;
                    while(p<end&&columns[p]!=i) ++p;
                    pc.diagonal_slots[i]=p==end?-1:p;
                }
                const auto slot=pc.diagonal_slots[i];
                pc.current_diagonal[i]=slot<0?0.:values[slot];
                pc.current_row_sum[i]=sum;
            } else pc.current_row_sum[i]+=sum;
        }
        error=MatSeqAIJRestoreArrayRead(block,&values);
    }
    PetscCall(MatRestoreRowIJ(block,0,PETSC_FALSE,PETSC_FALSE,&rows,&offsets,&columns,&done));
    if(error)return error;
    if constexpr(Diagonal) {
        pc.diagonal_graph=graph;
        pc.diagonal_id=id;
    }
    return PETSC_SUCCESS;
}

PetscErrorCode sample_cpu_aij(Mat matrix,AdaptivePcState& pc) {
    Mat owned=matrix,remote=nullptr;
    if(pc.distributed_aij) PetscCall(MatMPIAIJGetSeqAIJ(matrix,&owned,&remote,nullptr));
    PetscCall(sample_block<true>(owned,pc));
    if(remote) PetscCall(sample_block<false>(remote,pc));
    return PETSC_SUCCESS;
}
}

void AdaptivePcState::initialize(MPI_Comm comm,Mat matrix,bool eligible,KSP solver,bool verified_lu) {
    lu_reuse=verified_lu;
    PetscBool requested=lu_reuse?PETSC_TRUE:PETSC_FALSE;
    PetscBool retain=PETSC_FALSE,predict=PETSC_FALSE;
    collective::local_stage(comm,"Adaptive PC options",[&]{
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nonlinear_krylov_retain_on_refresh",&retain,nullptr));
        if(retain) EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nonlinear_krylov_predict",&predict,nullptr));
        if(lu_reuse) maximum_reuse=16;
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nonlinear_adaptive_pc",&requested,nullptr));
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-nonlinear_pc_max_reuse",&maximum_reuse,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-nonlinear_pc_change_tolerance",&change_tolerance,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-nonlinear_pc_iteration_growth",&iteration_growth,nullptr));
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-nonlinear_pc_probe_interval",&probe_interval,nullptr));
    });
    KSPType type=nullptr; EONSIM_PETSC(KSPGetType(solver,&type));
    const double settings[]={static_cast<double>(requested),static_cast<double>(maximum_reuse),
        change_tolerance,iteration_growth,static_cast<double>(probe_interval),double(retain),double(predict)};
    constexpr int count=sizeof(settings)/sizeof(settings[0]);
    double low[count]{},high[count]{};
    MPI_Allreduce(settings,low,count,MPI_DOUBLE,MPI_MIN,comm);
    MPI_Allreduce(settings,high,count,MPI_DOUBLE,MPI_MAX,comm);
    if(low[5]!=high[5]||(high[5]&&(!low[0]||!low[6])))
        throw std::runtime_error("-nonlinear_krylov_retain_on_refresh requires consistent adaptive PC and Krylov prediction");
    retain_history=retain;
    bool valid=std::equal(low,low+count,high)&&probe_interval>=1&&probe_interval<=1000&&maximum_reuse>=1&&maximum_reuse<=1000&&
        std::isfinite(change_tolerance)&&change_tolerance>0&&change_tolerance<=1&&
        std::isfinite(iteration_growth)&&iteration_growth>=1;
    PetscBool post=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nonlinear_verify_postsolve",&post,nullptr));
    valid=valid&&(!lu_reuse||requested)&&(!requested||(eligible&&type&&
        (post||std::strcmp(type,KSPFGMRES)==0||std::strcmp(type,KSPPIPEFGMRES)==0)));
    PetscBool seq=PETSC_FALSE,mpi=PETSC_FALSE,optimized=PETSC_TRUE;
    if(requested) {
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nonlinear_pc_aij_probe",&optimized,nullptr));
        EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(matrix),MATSEQAIJ,&seq));
        EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(matrix),MATMPIAIJ,&mpi));
    }
    // One rank requesting the reference code, or a different backend, keeps
    // every rank on the collective PETSc implementation.
    int bad[]={!valid,!optimized||(!seq&&!mpi)},any[2]{};
    if(MPI_Allreduce(bad,any,2,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS)
        throw std::runtime_error("Adaptive PC backend agreement failed");
    if(any[0]) throw std::runtime_error("Adaptive PC requires default Newton, fresh Jacobians, flexible GMRES or verified postsolve, no manual PC lag/reuse/EW, and identical valid policy options");
    enabled=requested;
    cpu_aij=enabled&&!any[1];
    distributed_aij=cpu_aij&&mpi;
    if(cpu_aij) {
        PetscInt rows=0;
        EONSIM_PETSC(MatGetLocalSize(matrix,&rows,nullptr));
        diagonal_slots.resize(rows);
        current_diagonal.resize(rows); current_row_sum.resize(rows);
        reference_diagonal.resize(rows); reference_row_sum.resize(rows);
    } else if(enabled) {
        EONSIM_PETSC(MatCreateVecs(matrix,diagonal.put(),nullptr));
        EONSIM_PETSC(VecDuplicate(diagonal.get(),row_sum.put()));
    }
}

void AdaptivePcState::begin_solve(const std::vector<double>& context) {
    rebuilds=reuses=drift_rebuilds=age_rebuilds=iteration_rebuilds=context_rebuilds=0;
    matrix_probes=deferred_probes=0;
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

bool AdaptivePcState::decide(Mat matrix,const std::function<void()>& before_probe) {
    const auto start=std::chrono::steady_clock::now();
    const bool mandatory=!ready||force||age>=maximum_reuse||iteration_trigger;
    if(probe_interval>1) {
        // Any rank may invalidate its physical context. Reach agreement before
        // skipping the matrix sample or entering a collective PETSc operation.
        const int need_probe=mandatory||(age+1)%probe_interval==0;
        int any_probe=0;
        MPI_Allreduce(&need_probe,&any_probe,1,MPI_INT,MPI_MAX,PetscObjectComm(reinterpret_cast<PetscObject>(matrix)));
        if(!any_probe) {
            ++deferred_probes; ++reuses;
            pending=true; pending_rebuild=false;
            monitor_seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
            return false;
        }
    }
    // All ranks took the same probe vote. Only now does a native
    // MatNest operator need the monolithic preconditioner coefficients.
    if(before_probe) before_probe();
    ++matrix_probes;
    PetscInt local_size=0;
    const PetscScalar *diag=nullptr,*rows=nullptr;
    PetscErrorCode sample_error=PETSC_SUCCESS;
    if(cpu_aij) {
        sample_error=sample_cpu_aij(matrix,*this);
        local_size=static_cast<PetscInt>(current_diagonal.size());
        diag=current_diagonal.data(); rows=current_row_sum.data();
    } else {
        EONSIM_PETSC(MatGetDiagonal(matrix,diagonal.get()));
        PetscBool split=PETSC_FALSE;
        EONSIM_PETSC(PetscObjectTypeCompare((PetscObject)matrix,MATNEST,&split));
        if(!split) EONSIM_PETSC(MatGetRowSumAbs(matrix,row_sum.get()));
        else {
            // The four column fields are disjoint, so absolute row sums add.
            IS fields[4];
            EONSIM_PETSC(MatNestGetISs(matrix,fields,nullptr));
            EONSIM_PETSC(VecSet(row_sum.get(),0.));
            for(int i=0;i<4;++i) {
                PetscOwner<Vec,VecDestroy> work;
                for(int k=0;k<4;++k) {
                    Mat leaf;
                    EONSIM_PETSC(MatNestGetSubMat(matrix,i,k,&leaf));
                    if(!k) EONSIM_PETSC(MatCreateVecs(leaf,nullptr,work.put()));
                    EONSIM_PETSC(MatGetRowSumAbs(leaf,work.get()));
                    EONSIM_PETSC(VecISAXPY(row_sum.get(),fields[i],1.,work.get()));
                }
            }
        }
        EONSIM_PETSC(VecGetLocalSize(diagonal.get(),&local_size));
        EONSIM_PETSC(VecGetArrayRead(diagonal.get(),&diag));
        EONSIM_PETSC(VecGetArrayRead(row_sum.get(),&rows));
    }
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
    // A numeric P refresh need not invalidate verified correction vectors.
    // Forced resets, changed time coefficients or a failure on any rank do.
    double local[]={drift,double(mandatory),double(sample_error!=PETSC_SUCCESS),
                    double(!ready||force),double(context_trigger)},global[5]{};
    if(MPI_Allreduce(local,global,5,MPI_DOUBLE,MPI_MAX,PetscObjectComm(reinterpret_cast<PetscObject>(matrix)))!=MPI_SUCCESS)
        throw std::runtime_error("Adaptive PC drift reduction failed");
    if(global[2])throw std::runtime_error("Adaptive PC could not read assembled AIJ coefficients");
    const bool rebuild=global[1]!=0||global[0]>change_tolerance;
    reset_history=!retain_history||global[3]!=0||global[4]!=0;
    if(rebuild) {
        if(cpu_aij) {
            reference_diagonal.swap(current_diagonal);
            reference_row_sum.swap(current_row_sum);
        } else {
            reference_diagonal.resize(local_size); reference_row_sum.resize(local_size);
            for(PetscInt i=0;i<local_size;++i) {
                reference_diagonal[i]=diag[i]; reference_row_sum[i]=rows[i];
            }
        }
        if(ready&&global[0]>change_tolerance) ++drift_rebuilds;
        if(ready&&age>=maximum_reuse) ++age_rebuilds;
        if(iteration_trigger) ++iteration_rebuilds;
        if(global[4]!=0) ++context_rebuilds;
        ++rebuilds;
        age=0; force=false; iteration_trigger=false; context_trigger=false;
    } else ++reuses;
    if(!cpu_aij) {
        EONSIM_PETSC(VecRestoreArrayRead(row_sum.get(),&rows));
        EONSIM_PETSC(VecRestoreArrayRead(diagonal.get(),&diag));
    }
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
        // A newly factored LU usually solves in one iteration, which is a
        // poor predictor for subsequent, slightly different Jacobians. Learn
        // from the first reuse per factor instead. Cap that sample so a bad
        // first reuse can itself trigger a rebuild, even on a long horizon.
        if(lu_reuse&&age==1)
            reference_iterations=std::clamp(iterations,PetscInt{1},PetscInt{4});
        const double threshold=std::max(static_cast<double>(reference_iterations+2),
                                         iteration_growth*reference_iterations);
        if(iterations>threshold) iteration_trigger=true;
    }
    return PETSC_SUCCESS;
}
}
