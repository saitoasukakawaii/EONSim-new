#include "hierarchy.hpp"
#include "../fsi_profile.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace eonsim::fsi_mg_detail {
PetscErrorCode Hierarchy::multiply(std::size_t level,Vec x,Vec y) {
    PetscFunctionBeginUser;
    if(level==0&&configuration.matrix_free_fine) {
        if(!exact_fine.get()) PetscFunctionReturn(PETSC_ERR_ARG_WRONGSTATE);
        if(configuration.field_scaling) {
            PetscCall(VecPointwiseMult(exact_input.get(),right_scale.get(),x));
            PetscCall(MatMult(exact_fine.get(),exact_input.get(),y));
            PetscCall(VecPointwiseMult(y,left_scale.get(),y));
        } else PetscCall(MatMult(exact_fine.get(),x,y));
        if(exact_is_shell) ++stats.matrix_free_fine_actions;
        else ++stats.fine_bootstrap_actions;
    } else if(configuration.single_precision&&level+1<levels.size()) PetscCall(levels[level].float_matrix.multiply(x,y,false));
    else PetscCall(MatMult(levels[level].matrix.get(),x,y));
    ++stats.level_matvecs;
    PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode Hierarchy::residual(std::size_t index,Vec rhs,Vec solution,bool zero_start) {
    PetscFunctionBeginUser;
    auto& level=levels[index];
    // cycle() establishes an exact zero initial correction on every rank.
    // Use that known state, not a norm or rank-local zero test, to omit one
    // sparse action and its halo exchange per noncoarse level. This also
    // covers restriction when the user explicitly disables presmoothing.
    if(zero_start) {
        PetscCall(VecCopy(rhs,level.residual.get()));
        ++stats.zero_start_skips;
    } else {
        PetscCall(multiply(index,solution,level.residual.get()));
        PetscCall(VecAYPX(level.residual.get(),-1.,rhs));
    }
    PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode Hierarchy::smooth(std::size_t index,Vec rhs,Vec solution,bool& valid,bool zero_start) {
    PetscFunctionBeginUser;
    auto& level=levels[index];
    PetscCall(residual(index,rhs,solution,zero_start));
    ++stats.smoother_applications;
    const auto error=profile_fsi_operation(level.smooth_event,[&]{
        return apply_fsi_level_smoother(level.smoother,level.residual.get(),level.correction.get());
    });
    if(error==PETSC_ERR_NOT_CONVERGED) {
        valid=false; PetscCall(VecSet(level.correction.get(),0.));
    } else PetscCall(error);
    PetscCall(VecAXPY(solution,1.,level.correction.get()));
    PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode Hierarchy::krylov_norm(Vec vector,PetscReal* norm) {
    PetscFunctionBeginUser;
    ++stats.coarse_krylov_reductions;
    PetscCall(VecNorm(vector,NORM_2,norm));
    PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode Hierarchy::krylov_dot(Vec first,Vec second,PetscScalar* product) {
    PetscFunctionBeginUser;
    ++stats.coarse_krylov_reductions;
    PetscCall(VecDot(first,second,product));
    PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode Hierarchy::minimize_coarse_residual(std::size_t index,bool& valid) {
    PetscFunctionBeginUser;
    auto& level=levels[index];
    // The first recursive cycle has produced z1=M*b. Minimize the full
    // coupled residual in at most two preconditioned directions. Row
    // equilibration defines the norm only; the coarse equations and all
    // transfer candidates remain unchanged.
    PetscCall(VecPointwiseMult(level.metric_residual.get(),level.krylov_scale.get(),level.rhs.get()));
    PetscReal rhs_norm=0.,first_norm=0.;
    if(configuration.communication_avoiding) {
        PetscCall(multiply(index,level.solution.get(),level.first_action.get()));
        PetscCall(VecPointwiseMult(level.first_action.get(),level.krylov_scale.get(),level.first_action.get()));
        // Both local norm contributions are ready before Begin. End both
        // requests before any failure branch; PETSc combines their MPI
        // reduction without a cancellation-prone Gram/norm identity.
        PetscCall(VecNormBegin(level.metric_residual.get(),NORM_2,&rhs_norm));
        PetscCall(VecNormBegin(level.first_action.get(),NORM_2,&first_norm));
        PetscCall(VecNormEnd(level.metric_residual.get(),NORM_2,&rhs_norm));
        PetscCall(VecNormEnd(level.first_action.get(),NORM_2,&first_norm));
        stats.coarse_krylov_reductions+=2;++stats.batched_reduction_groups;
    } else {
        PetscCall(krylov_norm(level.metric_residual.get(),&rhs_norm));
        if(std::isfinite(rhs_norm)&&rhs_norm>0) {
            PetscCall(multiply(index,level.solution.get(),level.first_action.get()));
            PetscCall(VecPointwiseMult(level.first_action.get(),level.krylov_scale.get(),level.first_action.get()));
            PetscCall(krylov_norm(level.first_action.get(),&first_norm));
        }
    }
    if(!std::isfinite(rhs_norm)) {
        valid=false;PetscCall(VecSet(level.solution.get(),0.));PetscFunctionReturn(PETSC_SUCCESS);
    }
    if(rhs_norm==0.) {PetscCall(VecSet(level.solution.get(),0.));PetscFunctionReturn(PETSC_SUCCESS);}
    if(!std::isfinite(first_norm)) {
        valid=false;PetscCall(VecSet(level.solution.get(),0.));PetscFunctionReturn(PETSC_SUCCESS);
    }
    if(first_norm==0.||!std::isfinite(1./first_norm)) {
        ++stats.coarse_krylov_rank_drops;
        stats.coarse_krylov_max_residual_ratio=std::max(stats.coarse_krylov_max_residual_ratio,1.);
        PetscCall(VecSet(level.solution.get(),0.));PetscFunctionReturn(PETSC_SUCCESS);
    }
    PetscCall(VecScale(level.first_action.get(),1./first_norm));
    PetscCall(VecScale(level.solution.get(),1./first_norm));
    PetscScalar alpha=0.;PetscCall(krylov_dot(level.first_action.get(),level.metric_residual.get(),&alpha));
    if(!std::isfinite(alpha)) {
        valid=false;PetscCall(VecSet(level.solution.get(),0.));PetscFunctionReturn(PETSC_SUCCESS);
    }
    ++stats.coarse_krylov_directions;
    PetscCall(VecAXPY(level.metric_residual.get(),-alpha,level.first_action.get()));
    PetscReal first_residual=0.;PetscCall(krylov_norm(level.metric_residual.get(),&first_residual));
    if(!std::isfinite(first_residual)) {
        valid=false;PetscCall(VecSet(level.solution.get(),0.));PetscFunctionReturn(PETSC_SUCCESS);
    }
    const double rank_tolerance=64.*(configuration.single_precision?
        std::numeric_limits<float>::epsilon():std::numeric_limits<double>::epsilon());
    const bool need_second=first_residual>rank_tolerance*rhs_norm;
    bool second_available=false;
    if(need_second&&std::isfinite(1./rhs_norm)) {
        // Use the next Arnoldi vector, rather than preconditioning the
        // first minimized residual again. The latter stagnates when the
        // first action is orthogonal to b, as can occur in saddle systems.
        PetscCall(VecPointwiseMult(level.second_rhs.get(),level.krylov_scale.get(),level.rhs.get()));
        PetscCall(VecScale(level.second_rhs.get(),1./rhs_norm));
        PetscCall(VecWAXPY(level.second_action.get(),-alpha/rhs_norm,
                          level.second_rhs.get(),level.first_action.get()));
        PetscScalar projection=0.;
        PetscCall(krylov_dot(level.second_rhs.get(),level.second_action.get(),&projection));
        PetscCall(VecAXPY(level.second_action.get(),-projection,level.second_rhs.get()));
        PetscReal next_norm=0.;PetscCall(krylov_norm(level.second_action.get(),&next_norm));
        if(!std::isfinite(next_norm)) {
            valid=false;PetscCall(VecSet(level.solution.get(),0.));PetscFunctionReturn(PETSC_SUCCESS);
        }
        if(next_norm>rank_tolerance&&std::isfinite(1./next_norm)) {
            PetscCall(VecPointwiseDivide(level.second_rhs.get(),level.second_action.get(),level.krylov_scale.get()));
            PetscCall(VecScale(level.second_rhs.get(),1./next_norm));
            second_available=true;
        }
    }
    if(second_available) {
        PetscCall(cycle(index,level.second_rhs.get(),level.second_solution.get(),valid));
        ++stats.coarse_revisits;
        PetscCall(multiply(index,level.second_solution.get(),level.second_action.get()));
        PetscCall(VecPointwiseMult(level.second_action.get(),level.krylov_scale.get(),level.second_action.get()));
        PetscReal unprojected_norm=0.;PetscCall(krylov_norm(level.second_action.get(),&unprojected_norm));
        if(!std::isfinite(unprojected_norm)) {
            valid=false;PetscCall(VecSet(level.solution.get(),0.));PetscFunctionReturn(PETSC_SUCCESS);
        }
        // Twice modified Gram-Schmidt on action vectors, with exactly the
        // same changes to their correction vectors, avoids normal equations
        // and protects against cancellation in almost dependent directions.
        for(int pass=0;pass<2;++pass) {
            PetscScalar beta=0.;PetscCall(krylov_dot(level.first_action.get(),level.second_action.get(),&beta));
            PetscCall(VecAXPY(level.second_action.get(),-beta,level.first_action.get()));
            PetscCall(VecAXPY(level.second_solution.get(),-beta,level.solution.get()));
        }
        PetscReal second_norm=0.;PetscCall(krylov_norm(level.second_action.get(),&second_norm));
        if(!std::isfinite(second_norm)) {
            valid=false;PetscCall(VecSet(level.solution.get(),0.));PetscFunctionReturn(PETSC_SUCCESS);
        }
        if(second_norm>rank_tolerance*unprojected_norm&&std::isfinite(1./second_norm)) {
            PetscCall(VecScale(level.second_action.get(),1./second_norm));
            PetscCall(VecScale(level.second_solution.get(),1./second_norm));
            PetscScalar gamma=0.;PetscCall(krylov_dot(level.second_action.get(),level.metric_residual.get(),&gamma));
            if(!std::isfinite(gamma)) {
                valid=false;PetscCall(VecSet(level.solution.get(),0.));PetscFunctionReturn(PETSC_SUCCESS);
            }
            PetscCall(VecScale(level.solution.get(),alpha));
            PetscCall(VecAXPY(level.solution.get(),gamma,level.second_solution.get()));
            ++stats.coarse_krylov_directions;
        } else {
            ++stats.coarse_krylov_rank_drops;
            PetscCall(VecScale(level.solution.get(),alpha));
        }
    } else {
        if(need_second) ++stats.coarse_krylov_rank_drops;
        PetscCall(VecScale(level.solution.get(),alpha));
    }
    // Recompute the residual of the actual returned correction. Native
    // FP32 sparse arithmetic need not exactly reproduce a QR combination.
    // Zero is in the trial subspace, so reject a finite increasing update
    // rather than allowing it to amplify the coarse error. Nonfinite
    // actions still propagate through the existing PC failure protocol.
    PetscCall(multiply(index,level.solution.get(),level.first_action.get()));
    PetscCall(VecPointwiseMult(level.first_action.get(),level.krylov_scale.get(),level.first_action.get()));
    PetscCall(VecPointwiseMult(level.metric_residual.get(),level.krylov_scale.get(),level.rhs.get()));
    PetscCall(VecAXPY(level.metric_residual.get(),-1.,level.first_action.get()));
    PetscReal final_norm=0.;PetscCall(krylov_norm(level.metric_residual.get(),&final_norm));
    if(!std::isfinite(final_norm)) {
        valid=false;PetscCall(VecSet(level.solution.get(),0.));PetscFunctionReturn(PETSC_SUCCESS);
    }
    if(final_norm>rhs_norm) {
        ++stats.coarse_krylov_rejections;final_norm=rhs_norm;
        PetscCall(VecSet(level.solution.get(),0.));
    }
    stats.coarse_krylov_max_residual_ratio=std::max(stats.coarse_krylov_max_residual_ratio,final_norm/rhs_norm);
    PetscFunctionReturn(PETSC_SUCCESS);
}
// Report absolute field norms in the level coordinates. Recompute the
// Galerkin residual from the returned correction, including on Telescope's
// full parent communicator. The probe is restricted to assembled FP64.

PetscErrorCode Hierarchy::cycle(std::size_t index,Vec rhs,Vec solution,bool& valid) {
    PetscFunctionBeginUser;
    auto& level=levels[index]; PetscCall(VecSet(solution,0.));
    const bool sample=configuration.probe_first_cycle&&stats.applications==configuration.probe_application;
    const bool capture=sample&&!level.exported&&(configuration.export_level_mask&(1<<index));
    if(capture) {
        level.exported=true;
        PetscCall(export_stage(index,"initial",rhs,solution));
    }
    if(sample) PetscCall(probe(index,"initial",rhs,solution));
    if(index+1==levels.size()) {
        if(sample) PetscCall(MatViewFromOptions(level.matrix.get(),reinterpret_cast<PetscObject>(coarse.get()),"-probe_mat_view"));
        ++stats.coarse_solves;
        const auto error=profile_fsi_operation(level.coarse_event,[&]{return KSPSolve(coarse.get(),rhs,solution);});
        if(error) PetscFunctionReturn(error);
        PetscInt iterations=0;PetscCall(KSPGetIterationNumber(coarse.get(),&iterations));
        stats.coarse_iterations+=iterations;
        KSPConvergedReason reason=KSP_CONVERGED_ITERATING; PC pc=nullptr; PCFailedReason failure=PC_NOERROR;
        PetscCall(KSPGetConvergedReason(coarse.get(),&reason)); PetscCall(KSPGetPC(coarse.get(),&pc));
        PetscCall(PCGetFailedReason(pc,&failure));
        if(sample) PetscCall(probe(index,"coarse_return",rhs,solution));
        if(capture) PetscCall(export_stage(index,"coarse_return",rhs,solution));
        if(reason<=0||failure!=PC_NOERROR) { valid=false; PetscCall(VecSet(solution,0.)); }
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    for(PetscInt step=0;step<configuration.pre_smooth;++step)
        PetscCall(smooth(index,rhs,solution,valid,step==0));
    PetscCall(residual(index,rhs,solution,configuration.pre_smooth==0));
    if(sample) PetscCall(probe(index,"presmoothed",rhs,solution));
    if(capture) PetscCall(export_stage(index,"presmoothed",rhs,solution));
    auto& coarse_level=levels[index+1];
    Vec restriction_input=level.residual.get();
    if(level.restriction_weights.get()) {
        PetscCall(VecPointwiseMult(level.restriction_input.get(),level.restriction_weights.get(),restriction_input));
        restriction_input=level.restriction_input.get();
    }
    PetscCall(profile_fsi_operation(level.restrict_event,[&]{
        if(configuration.single_precision) return level.float_transfer.multiply(restriction_input,coarse_level.rhs.get(),true);
        return MatMultTranspose(level.prolongation.get(),restriction_input,coarse_level.rhs.get());
    }));
    PetscCall(cycle(index+1,coarse_level.rhs.get(),coarse_level.solution.get(),valid));
    if(configuration.k_cycle&&index+2<levels.size()) {
        PetscCall(minimize_coarse_residual(index+1,valid));
    } else if(configuration.w_cycle&&index+2<levels.size()) {
        PetscCall(multiply(index+1,coarse_level.solution.get(),coarse_level.second_rhs.get()));
        PetscCall(VecAYPX(coarse_level.second_rhs.get(),-1.,coarse_level.rhs.get()));
        PetscCall(cycle(index+1,coarse_level.second_rhs.get(),coarse_level.second_solution.get(),valid));
        PetscCall(VecAXPY(coarse_level.solution.get(),1.,coarse_level.second_solution.get()));
        ++stats.coarse_revisits;
    }
    if(capture&&configuration.alternative_kind&&PetscInt(index)==configuration.alternative_level) {
        if(configuration.alternative_kind==1) {
            PetscOwner<PetscViewer,PetscViewerDestroy> input;
            PetscCall(PetscViewerBinaryOpen(comm,"candidate.petsc",FILE_MODE_READ,input.put()));
            PetscCall(VecLoad(coarse_level.solution.get(),input.get()));
        } else {
            // Direct solve of this *immediate* child equation on its parent communicator.
            // This differs from switching only the terminal hierarchy factorization.
            PetscOwner<KSP,KSPDestroy> direct;
            PetscCall(KSPCreate(comm,direct.put()));
            PetscCall(KSPSetType(direct.get(),KSPPREONLY));
            PetscCall(KSPSetOperators(direct.get(),coarse_level.matrix.get(),coarse_level.matrix.get()));
            PC factor=nullptr;
            PetscCall(KSPGetPC(direct.get(),&factor));
            PetscCall(PCSetType(factor,PCLU));
            PetscCall(PCFactorSetMatSolverType(factor,MATSOLVERMUMPS));
            PetscCall(KSPSolve(direct.get(),coarse_level.rhs.get(),coarse_level.solution.get()));
            KSPConvergedReason reason;
            PetscCall(KSPGetConvergedReason(direct.get(),&reason));
            PetscOwner<Vec,VecDestroy> defect;
            PetscCall(VecDuplicate(coarse_level.rhs.get(),defect.put()));
            PetscCall(MatMult(coarse_level.matrix.get(),coarse_level.solution.get(),defect.get()));
            PetscCall(VecAXPY(defect.get(),-1.,coarse_level.rhs.get()));
            PetscReal norm=0.,bnorm=0.;
            PetscCall(VecNorm(defect.get(),NORM_2,&norm));
            PetscCall(VecNorm(coarse_level.rhs.get(),NORM_2,&bnorm));
            PetscCall(PetscPrintf(comm,"mg_direct_child level=%zu reason=%d residual=%.17g rhs=%.17g\n",
                                  index,int(reason),double(norm),double(bnorm)));
            PetscCheck(reason>0&&std::isfinite(norm)&&norm<=1e-9*bnorm,comm,
                       PETSC_ERR_NOT_CONVERGED,"Immediate child direct solve failed its residual check");
        }
        PetscCall(PetscPrintf(comm,"mg_alternative_applied level=%zu application=%" PetscInt_FMT
            " kind=%" PetscInt_FMT "\n",index,configuration.probe_application,configuration.alternative_kind));
    }
    PetscCall(profile_fsi_operation(level.prolong_event,[&]{
        if(configuration.single_precision) return level.float_transfer.multiply(coarse_level.solution.get(),level.correction.get(),false);
        return MatMult(level.prolongation.get(),coarse_level.solution.get(),level.correction.get());
    }));
    PetscReal weight=1.;
    if(configuration.minimize_prolongation) {
        // Use the actual residual after presmoothing. Restriction and the
        // recursive coarse cycle leave this level's residual untouched.
        Vec action=level.prolongated_action.get();
        PetscCall(multiply(index,level.correction.get(),action));
        Vec vectors[]={level.residual.get(),action};
        PetscScalar dots[2]{};
        PetscCall(VecMDot(action,2,vectors,dots));
        const auto cross=PetscRealPart(dots[0]),squared=PetscRealPart(dots[1]);
        if(!std::isfinite(cross)||!std::isfinite(squared)||squared<0.) {
            valid=false;
            PetscFunctionReturn(PETSC_SUCCESS);
        }
        weight=squared>0.?std::clamp(cross/squared,PetscReal(0.),PetscReal(1.)):0.;
        if(sample) PetscCall(PetscPrintf(comm,"mg_prolongation level=%zu weight=%.17g\n",index,double(weight)));
    }
    PetscCall(VecAXPY(solution,weight,level.correction.get()));
    if(sample) PetscCall(probe(index,"corrected",rhs,solution));
    if(capture) PetscCall(export_stage(index,"corrected",rhs,solution));
    for(PetscInt step=0;step<configuration.post_smooth;++step) PetscCall(smooth(index,rhs,solution,valid));
    if(capture) {
        PetscCall(probe(index,"postsmooth",rhs,solution));
        PetscCall(export_stage(index,"postsmooth",rhs,solution));
    }
    // No coarse correction is allowed on exact constraint rows. Correct
    // them directly even when a normal-equation smoother was selected.
    const PetscScalar* b=nullptr; PetscScalar* x=nullptr;
    PetscCall(VecGetArrayRead(rhs,&b)); PetscCall(VecGetArray(solution,&x));
    for(std::size_t row=0;row<level.data.active.size();++row)
        if(!level.data.active[row]) x[row]=b[row];
    PetscCall(VecRestoreArray(solution,&x)); PetscCall(VecRestoreArrayRead(rhs,&b));
    if(index==0&&configuration.solid_block_return) {
        PetscCall(solid_return(rhs,solution,valid,capture));
        if(capture) {
            PetscCall(probe(index,"solid_block_return",rhs,solution));
            PetscCall(export_stage(index,"solid_block_return",rhs,solution));
        }
    }
    if(sample) PetscCall(probe(index,"returned",rhs,solution));
    if(capture) PetscCall(export_stage(index,"returned",rhs,solution));
    PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode Hierarchy::apply(PC pc,Vec input,Vec output) {
    PetscFunctionBeginUser;
    if(!ready||(configuration.matrix_free_fine&&!exact_fine.get())) {
        PetscCall(PCSetFailedReason(pc,PC_SUBPC_ERROR)); PetscCall(VecSet(output,PETSC_INFINITY));
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    bool valid=true;
    if(configuration.field_scaling) {
        PetscCall(VecPointwiseMult(scaled_input.get(),left_scale.get(),input));
        PetscCall(cycle(0,scaled_input.get(),scaled_output.get(),valid));
        PetscCall(VecPointwiseMult(output,right_scale.get(),scaled_output.get()));
    } else PetscCall(cycle(0,input,output,valid));
    if(configuration.adaptive_hierarchy&&(stats.applications+1)%configuration.adaptive_interval==0) {
        if(configuration.matrix_free_fine) PetscCall(MatMult(exact_fine.get(),output,adaptive_action.get()));
        else PetscCall(MatMult(source_reference.get(),output,adaptive_action.get()));
        PetscCall(VecAYPX(adaptive_action.get(),-1.,input));
        PetscReal rn=0.,bn=0.;
        if(configuration.communication_avoiding) {
            PetscCall(VecNormBegin(adaptive_action.get(),NORM_2,&rn));
            PetscCall(VecNormBegin(input,NORM_2,&bn));
            PetscCall(VecNormEnd(adaptive_action.get(),NORM_2,&rn));
            PetscCall(VecNormEnd(input,NORM_2,&bn));
            ++stats.batched_reduction_groups;
        } else {PetscCall(VecNorm(adaptive_action.get(),NORM_2,&rn));PetscCall(VecNorm(input,NORM_2,&bn));}
        const double ratio=bn>0?rn/bn:0.;
        stats.adaptive_residual_ratio=ratio;++stats.adaptive_probes;
        if(!std::isfinite(ratio)) valid=false;
        else if(ratio>configuration.adaptive_threshold) adaptation_pending=true;
    }
    const PetscScalar* result=nullptr; PetscInt local=0;
    PetscCall(VecGetLocalSize(output,&local)); PetscCall(VecGetArrayRead(output,&result));
    for(PetscInt i=0;i<local;++i) valid=valid&&std::isfinite(result[i]);
    PetscCall(VecRestoreArrayRead(output,&result)); ++stats.applications;
    if(!valid) { PetscCall(PCSetFailedReason(pc,PC_SUBPC_ERROR)); PetscCall(VecSet(output,PETSC_INFINITY)); }
    PetscFunctionReturn(PETSC_SUCCESS);
}
} // namespace eonsim::fsi_mg_detail
