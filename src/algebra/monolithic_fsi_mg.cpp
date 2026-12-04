#include "eonsim/monolithic_fsi_mg.hpp"
#include "fsi_mg_options.hpp"
#include "fsi_mg_transfer.hpp"
#include "fsi_profile.hpp"
#include "eonsim/fsi_level_smoother.hpp"
#include "eonsim/native_float_sparse.hpp"
#include "eonsim/distributed_mg_layout.hpp"
#include <petscblaslapack.h>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <tuple>

namespace eonsim {
namespace {
constexpr const char* shell_name="EONSim all-field monolithic FSI multigrid";
using fsi_mg_detail::check;
void option_default(const std::string& name,const char* value) {
    PetscBool set=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,name.c_str(),&set));
    if(!set) EONSIM_PETSC(PetscOptionsSetValue(nullptr,name.c_str(),value));
}
using fsi_mg_detail::Options;
using fsi_mg_detail::options;
using fsi_mg_detail::Candidate;
using fsi_mg_detail::LevelData;
using fsi_mg_detail::is_pressure;
using fsi_mg_detail::fine_data;
using fsi_mg_detail::tentative_transfer;
using fsi_mg_detail::minimize_transfer_energy;
using fsi_mg_detail::audit_pressure_pairs;
struct Level {
    bool exported=false;
    PetscOwner<IS,ISDestroy> solid_rows;
    PetscOwner<Mat,MatDestroy> solid_matrix;
    PetscOwner<KSP,KSPDestroy> solid_solver;
    PetscOwner<Vec,VecDestroy> solid_delta;
    PetscInt solid_near_null_modes=0;
    PetscLogEvent solid_extract_event=-1,solid_update_event=-1,solid_setup_event=-1,solid_apply_event=-1;
    PetscLogEvent smooth_event=-1,restrict_event=-1,prolong_event=-1,coarse_event=-1,schur_event=-1;
    PetscOwner<Mat,MatDestroy> matrix,prolongation,restriction_form;
    LevelData data;
    std::shared_ptr<FsiLevelSmoother> smoother;
    PetscOwner<Vec,VecDestroy> rhs,solution,residual,correction,second_rhs,second_solution,probe_residual,prolongated_action;
    PetscOwner<Vec,VecDestroy> restriction_weights,restriction_input;
    PetscOwner<Vec,VecDestroy> krylov_scale,first_action,second_action,metric_residual;
    NativeFloatSparse float_matrix,float_transfer;
};
struct Hierarchy {
    MPI_Comm comm;
    Options configuration;
    std::string prefix;
    std::vector<std::array<double,3>> reference_coordinates;
    std::vector<Level> levels;
    PetscOwner<Mat,MatDestroy> source_reference,exact_fine;
    PetscOwner<Vec,VecDestroy> exact_input,adaptive_action;
    std::vector<std::array<double,2>> hierarchy_reference;
    // Exact B-only generation signature. The entry mask covers the fixed
    // pressure-row graph including numerical zeros; reference values include
    // every active primal column, local or remote. This is not a hash.
    std::vector<unsigned char> divergence_entries;
    std::vector<double> divergence_reference;
    PetscInt hierarchy_age=0;
    bool adaptation_pending=false,exact_is_shell=false;
    PetscOwner<Vec,VecDestroy> left_scale,right_scale,scaled_input,scaled_output;
    PetscOwner<KSP,KSPDestroy> coarse;
    MonolithicFsiMgStats stats;
    PC owner=nullptr;
    PetscObjectState graph=0,numeric_state=0;
    bool ready=false;
    Hierarchy(MPI_Comm communicator,Mat matrix,const std::vector<DofKey>& semantics,
        const std::vector<std::array<double,3>>& coordinates,
        const std::vector<unsigned char>& trace,const Options& selected,const std::string& options_prefix,
        bool emit_report=true,bool keep_coordinates=true):
        comm(communicator),configuration(selected),prefix(options_prefix),
        reference_coordinates(keep_coordinates?coordinates:std::vector<std::array<double,3>>{}) {
        Level fine;
        EONSIM_PETSC(MatGetNonzeroState(matrix,&graph));
        EONSIM_PETSC(PetscObjectReference(reinterpret_cast<PetscObject>(matrix)));*source_reference.put()=matrix;
        fine.data=fine_data(comm,matrix,semantics,coordinates,trace,configuration.fsi_candidates);
        if(configuration.field_scaling) {
            EONSIM_PETSC(MatDuplicate(matrix,MAT_COPY_VALUES,fine.matrix.put()));
            equilibrate(fine.matrix.get(),fine.data);
        } else {
            EONSIM_PETSC(PetscObjectReference(reinterpret_cast<PetscObject>(matrix)));*fine.matrix.put()=matrix;
        }
        levels.push_back(std::move(fine));
        MatInfo fine_info{};EONSIM_PETSC(MatGetInfo(matrix,MAT_GLOBAL_SUM,&fine_info));
        const double fine_nnz=std::max(1.,static_cast<double>(fine_info.nz_used));
        double hierarchy_nnz=fine_nnz;
        double level_nnz=fine_info.nz_used;
        for(PetscInt depth=1;depth<configuration.max_levels;++depth) {
            PetscInt global=0; EONSIM_PETSC(MatGetSize(levels.back().matrix.get(),&global,nullptr));
            if(global<=configuration.coarse_limit) break;
            if(depth==1&&configuration.field_scaling&&(configuration.pressure_supremizers||
               configuration.divergence_preserving||configuration.pressure_image_modes))
                prepare_restriction_weights(levels.back());
            auto transfer=tentative_transfer(comm,levels.back().matrix.get(),levels.back().data,configuration,
                                             levels.back().restriction_weights.get());
            for(int retry=0;configuration.adaptive_hierarchy&&retry<2&&transfer.matrix.get()&&
                static_cast<double>(transfer.stats.coarse_rows)>configuration.max_coarse_ratio*global&&
                configuration.aggregate_nodes<128;++retry) {
                configuration.aggregate_nodes=std::min<PetscInt>(128,2*configuration.aggregate_nodes);
                transfer=tentative_transfer(comm,levels.back().matrix.get(),levels.back().data,configuration,
                    levels.back().restriction_weights.get());
            }
            if(!transfer.matrix.get()) break;
            if(static_cast<double>(transfer.stats.coarse_rows)>
               configuration.max_coarse_ratio*static_cast<double>(global)) {
                stats.weak_coarsening_stop_rows=global;
                stats.weak_coarsening_proposed_rows=transfer.stats.coarse_rows;
                break;
            }
            if(!transfer.energy_completed)
                minimize_transfer_energy(comm,levels.back().matrix.get(),levels.back().data,transfer,configuration.energy_steps,configuration.saddle_point);
            Level next;
            if(depth==1&&configuration.field_scaling) {
                // P interpolates scaled unknowns y, x=R*y. Retain the original
                // physical Galerkin test space R*P: Q^T=P^T*R*L^-1 and
                // Q^T*(L*A*R)*P=(R*P)^T*A*(R*P). Using plain P^T here would
                // change the test space whenever independent field row/column
                // scales differ, and can destroy mixed coarse stability.
                auto& parent=levels.back();
                prepare_restriction_weights(parent);
                EONSIM_PETSC(VecDuplicate(left_scale.get(),parent.restriction_input.put()));
                EONSIM_PETSC(MatDuplicate(parent.matrix.get(),MAT_COPY_VALUES,parent.restriction_form.put()));
                EONSIM_PETSC(MatDiagonalScale(parent.restriction_form.get(),parent.restriction_weights.get(),nullptr));
                EONSIM_PETSC(MatPtAP(parent.restriction_form.get(),transfer.matrix.get(),MAT_INITIAL_MATRIX,PETSC_DEFAULT,next.matrix.put()));
                if(!configuration.reuse_hierarchy) {
                    EONSIM_PETSC(MatProductClear(next.matrix.get()));
                    parent.restriction_form=PetscOwner<Mat,MatDestroy>{};
                }
            } else {
                EONSIM_PETSC(MatPtAP(levels.back().matrix.get(),transfer.matrix.get(),MAT_INITIAL_MATRIX,PETSC_DEFAULT,next.matrix.put()));
            }
            MatInfo next_info{},transfer_info{};
            EONSIM_PETSC(MatGetInfo(next.matrix.get(),MAT_LOCAL,&next_info));
            EONSIM_PETSC(MatGetInfo(transfer.matrix.get(),MAT_LOCAL,&transfer_info));
            const double local_nnz[]={next_info.nz_used,transfer_info.nz_used};
            double global_nnz[2]{};
            EONSIM_PETSC(MPI_Allreduce(local_nnz,global_nnz,2,MPI_DOUBLE,MPI_SUM,comm));
            const double proposed=hierarchy_nnz+global_nnz[0];
            if(configuration.adaptive_hierarchy&&proposed>configuration.maximum_complexity*fine_nnz) {
                stats.complexity_stop_rows=global;break;
            }
            hierarchy_nnz=proposed;stats.operator_complexity=hierarchy_nnz/fine_nnz;
            stats.interpolation_complexity+=global_nnz[1]/fine_nnz;
            transfer.stats.operator_nnz=level_nnz;
            transfer.stats.coarse_operator_nnz=level_nnz=global_nnz[0];
            transfer.stats.interpolation_nnz=global_nnz[1];
            audit_pressure_pairs(comm,next.matrix.get(),transfer);
            levels.back().prolongation=std::move(transfer.matrix);
            next.data=std::move(transfer.coarse); stats.transfers.push_back(transfer.stats);
            levels.push_back(std::move(next));
        }
        stats.levels=static_cast<PetscInt>(levels.size()); stats.single_precision=configuration.single_precision;
        stats.native_fp32=configuration.native_fp32;stats.field_scaling=configuration.field_scaling;
        stats.fsi_candidates=configuration.fsi_candidates;stats.w_cycle=configuration.w_cycle;stats.k_cycle=configuration.k_cycle;
        stats.pressure_supremizers=configuration.pressure_supremizers;
        stats.saddle_point=configuration.saddle_point;stats.divergence_preserving=configuration.divergence_preserving;stats.divergence_commuting=configuration.divergence_commuting;
        stats.distributed_aggregation=configuration.distributed_aggregation;
        stats.adaptive_hierarchy=configuration.adaptive_hierarchy;stats.reuse_hierarchy=configuration.reuse_hierarchy;
        stats.matrix_free_fine=configuration.matrix_free_fine;
        for(std::size_t level=0;level<levels.size();++level) {
            auto& data=levels[level];
            if(configuration.profile_levels) {
                const std::string name="FSI_L"+std::to_string(level)+"_";
                auto register_event=[&](const char* suffix,PetscLogEvent& event) {
                    EONSIM_PETSC(PetscLogEventRegister((name+suffix).c_str(),PC_CLASSID,&event));
                };
                if(level+1==levels.size()) register_event("Coarse",data.coarse_event);
                else {
                    if(level==0&&configuration.solid_block_return) {
                        register_event("SolidExtract",data.solid_extract_event);
                        register_event("SolidUpdate",data.solid_update_event);
                        register_event("SolidSetup",data.solid_setup_event);
                        register_event("SolidApply",data.solid_apply_event);
                    }
                    register_event("Smooth",data.smooth_event);
                    register_event("Schur",data.schur_event);
                    register_event("Restrict",data.restrict_event);
                    register_event("Prolong",data.prolong_event);
                }
            }
            EONSIM_PETSC(MatCreateVecs(data.matrix.get(),data.solution.put(),data.rhs.put()));
            EONSIM_PETSC(VecDuplicate(data.rhs.get(),data.residual.put()));
            if(configuration.minimize_prolongation&&level+1<levels.size())
                EONSIM_PETSC(VecDuplicate(data.rhs.get(),data.prolongated_action.put()));
            if(configuration.probe_first_cycle) EONSIM_PETSC(VecDuplicate(data.rhs.get(),data.probe_residual.put()));
            EONSIM_PETSC(VecDuplicate(data.rhs.get(),data.correction.put()));
            if((configuration.w_cycle||configuration.k_cycle)&&level>0&&level+1<levels.size()) {
                EONSIM_PETSC(VecDuplicate(data.rhs.get(),data.second_rhs.put()));
                EONSIM_PETSC(VecDuplicate(data.rhs.get(),data.second_solution.put()));
            }
            if(configuration.k_cycle&&level>0&&level+1<levels.size()) {
                EONSIM_PETSC(VecDuplicate(data.rhs.get(),data.krylov_scale.put()));
                EONSIM_PETSC(VecDuplicate(data.rhs.get(),data.first_action.put()));
                EONSIM_PETSC(VecDuplicate(data.rhs.get(),data.second_action.put()));
                EONSIM_PETSC(VecDuplicate(data.rhs.get(),data.metric_residual.put()));
                update_krylov_scale(data);
            }
            if(level+1<levels.size()) {
                auto smoother_options=configuration.smoother;
                smoother_options.schur_event=data.schur_event;
                // A coarse semantic entity is already a complete mixed
                // aggregate basis, including its spectral columns. Growing it
                // through a filled Galerkin graph can turn a bounded patch into
                // most of the level. Keep whole aggregate blocks by default;
                // inter-aggregate couplings remain in every full level matvec.
                if(level>0) smoother_options.patches.overlap=configuration.coarse_patch_overlap;
                data.smoother=make_fsi_level_smoother(comm,data.matrix.get(),data.data.semantics,data.data.trace,smoother_options);
                if(configuration.single_precision) {
                    if(level>0||!configuration.matrix_free_fine) data.float_matrix.update(data.matrix.get());
                    data.float_transfer.update(data.prolongation.get());
                    stats.fp32_value_bytes+=(data.float_matrix.values.size()+data.float_transfer.values.size())*sizeof(float);
                }
            }
        }
        if(configuration.matrix_free_fine) EONSIM_PETSC(VecDuplicate(levels.front().rhs.get(),exact_input.put()));
        if(configuration.adaptive_hierarchy) EONSIM_PETSC(VecDuplicate(levels.front().rhs.get(),adaptive_action.put()));
        if(configuration.reuse_hierarchy) {
            hierarchy_reference=numeric_signature(matrix);
            if(configuration.divergence_commuting) prepare_divergence_reference(matrix);
        }
        if(configuration.solid_block_return&&levels.size()>1) setup_solid_return();
        configure_coarse();
        update_storage_stats();
        if(configuration.native_fp32) release_native_setup();
        EONSIM_PETSC(MatGetState(matrix,&numeric_state));
        ready=true; stats.refreshes=1; stats.hierarchy_rebuilds=1;
        if(emit_report) report();
    }
    void attach_solid_near_nullspace(Level& fine) {
        PetscInt begin=0,end=0,selected_local=0,matrix_local=0;
        EONSIM_PETSC(MatGetOwnershipRange(fine.matrix.get(),&begin,&end));
        EONSIM_PETSC(ISGetLocalSize(fine.solid_rows.get(),&selected_local));
        EONSIM_PETSC(MatGetLocalSize(fine.solid_matrix.get(),&matrix_local,nullptr));
        check(comm,selected_local==matrix_local,
            "structural submatrix ownership does not match its selected row ordering");
        const PetscInt* selected=nullptr;
        EONSIM_PETSC(ISGetIndices(fine.solid_rows.get(),&selected));
        std::vector<PetscInt> selected_rows(static_cast<std::size_t>(selected_local));
        for(PetscInt i=0;i<selected_local;++i) selected_rows[static_cast<std::size_t>(i)]=selected[i];
        EONSIM_PETSC(ISRestoreIndices(fine.solid_rows.get(),&selected));

        // fine_data() already constructs six physical rigid-body candidates:
        // translations [3,4,5] and rotations [16,17,18]. In a field-scaled
        // hierarchy equilibrate() has already transformed these right modes by
        // R_s^{-1}, which is the correct basis for A_hat_ss=L_s*A_ss*R_s.
        // Keep the submatrix scalar: the principal IS is ragged and cannot be
        // assigned a false uniform block size or passed to the block rigid-body helper.
        std::vector<PetscOwner<Vec,VecDestroy>> basis;
        constexpr PetscInt candidate_modes[]={3,4,5,16,17,18};
        for(const PetscInt candidate_index:candidate_modes) {
            PetscOwner<Vec,VecDestroy> mode;
            EONSIM_PETSC(MatCreateVecs(fine.solid_matrix.get(),mode.put(),nullptr));
            PetscInt local_size=0;
            EONSIM_PETSC(VecGetLocalSize(mode.get(),&local_size));
            check(comm,local_size==selected_local,
                "structural near-nullspace vector has incompatible local ownership");
            EONSIM_PETSC(VecSet(mode.get(),0.));
            PetscScalar* values=nullptr;
            EONSIM_PETSC(VecGetArray(mode.get(),&values));
            bool valid=true;
            for(PetscInt i=0;i<selected_local;++i) {
                const PetscInt local_row=selected_rows[static_cast<std::size_t>(i)]-begin;
                if(local_row<0||local_row>=static_cast<PetscInt>(fine.data.candidates.size())) {
                    valid=false;
                    continue;
                }
                const double value=fine.data.candidates[static_cast<std::size_t>(local_row)][candidate_index];
                valid=valid&&std::isfinite(value);
                values[i]=value;
            }
            EONSIM_PETSC(VecRestoreArray(mode.get(),&values));
            check(comm,valid,"structural near-nullspace row is outside the fine semantic layout");

            PetscReal original_norm=0.;
            EONSIM_PETSC(VecNorm(mode.get(),NORM_2,&original_norm));
            check(comm,std::isfinite(original_norm),"nonfinite structural rigid-body candidate");
            if(original_norm==0.) continue;

            // Two-pass distributed modified Gram-Schmidt removes modes made
            // dependent by ragged components, constraints, or degenerate geometry.
            for(int pass=0;pass<2;++pass) for(const auto& q:basis) {
                PetscScalar coefficient=0.;
                EONSIM_PETSC(VecDot(q.get(),mode.get(),&coefficient));
                EONSIM_PETSC(VecAXPY(mode.get(),-coefficient,q.get()));
            }
            PetscReal norm=0.;
            EONSIM_PETSC(VecNorm(mode.get(),NORM_2,&norm));
            check(comm,std::isfinite(norm),"nonfinite orthogonalized structural rigid-body candidate");
            if(norm<=256.*std::numeric_limits<double>::epsilon()*original_norm) continue;
            EONSIM_PETSC(VecScale(mode.get(),1./norm));
            basis.push_back(std::move(mode));
        }

        fine.solid_near_null_modes=0;
        stats.solid_near_null_modes=0;
        if(basis.empty()) {
            EONSIM_PETSC(MatSetNearNullSpace(fine.solid_matrix.get(),nullptr));
            return;
        }

        bool orthonormal=true;
        for(std::size_t i=0;i<basis.size();++i) {
            PetscReal norm=0.;
            EONSIM_PETSC(VecNorm(basis[i].get(),NORM_2,&norm));
            orthonormal=orthonormal&&std::isfinite(norm)&&std::abs(norm-1.)<=1e-12;
            for(std::size_t j=0;j<i;++j) {
                PetscScalar product=0.;
                EONSIM_PETSC(VecDot(basis[i].get(),basis[j].get(),&product));
                orthonormal=orthonormal&&std::isfinite(PetscRealPart(product))&&
                    std::abs(PetscRealPart(product))<=1e-12;
            }
        }
        check(comm,orthonormal,"structural near-nullspace basis is not globally orthonormal");

        std::vector<Vec> vectors;
        vectors.reserve(basis.size());
        for(const auto& mode:basis) vectors.push_back(mode.get());
        PetscOwner<MatNullSpace,MatNullSpaceDestroy> near_nullspace;
        EONSIM_PETSC(MatNullSpaceCreate(comm,PETSC_FALSE,static_cast<PetscInt>(vectors.size()),
            vectors.data(),near_nullspace.put()));
        // This is a near-nullspace for GAMG, not an assertion that the dynamic,
        // constrained structural tangent has an exact rigid-body nullspace.
        EONSIM_PETSC(MatSetNearNullSpace(fine.solid_matrix.get(),near_nullspace.get()));

        MatNullSpace attached=nullptr;
        EONSIM_PETSC(MatGetNearNullSpace(fine.solid_matrix.get(),&attached));
        PetscInt attached_modes=0;
        if(attached) EONSIM_PETSC(MatNullSpaceGetVecs(attached,nullptr,&attached_modes,nullptr));
        check(comm,attached!=nullptr&&attached_modes==static_cast<PetscInt>(vectors.size()),
            "PETSc did not retain the complete structural near-nullspace basis");
        fine.solid_near_null_modes=attached_modes;
        stats.solid_near_null_modes=attached_modes;
    }
    void setup_solid_return() {
        auto& fine=levels.front();
        fine.solid_near_null_modes=0;
        stats.solid_near_null_modes=0;
        if(!fine.solid_rows.get()) {
            PetscInt begin=0,end=0;
            EONSIM_PETSC(MatGetOwnershipRange(fine.matrix.get(),&begin,&end));
            std::vector<PetscInt> rows;
            for(PetscInt i=begin;i<end;++i)
                if(fine.data.active[i-begin]&&field(fine.data.semantics[i-begin])==2) rows.push_back(i);
            EONSIM_PETSC(ISCreateGeneral(comm,static_cast<PetscInt>(rows.size()),rows.data(),PETSC_COPY_VALUES,fine.solid_rows.put()));
        }
        PetscInt rows=0;
        EONSIM_PETSC(ISGetSize(fine.solid_rows.get(),&rows));
        if(!rows) return;
        auto reuse=fine.solid_matrix.get()?MAT_REUSE_MATRIX:MAT_INITIAL_MATRIX;
        EONSIM_PETSC(profile_fsi_operation(reuse==MAT_INITIAL_MATRIX?fine.solid_extract_event:fine.solid_update_event,[&]{
            return MatCreateSubMatrix(fine.matrix.get(),fine.solid_rows.get(),fine.solid_rows.get(),reuse,fine.solid_matrix.put());
        }));
        if(!fine.solid_solver.get()) {
            EONSIM_PETSC(KSPCreate(comm,fine.solid_solver.put()));
            PC pc=nullptr;
            EONSIM_PETSC(KSPGetPC(fine.solid_solver.get(),&pc));
            if(configuration.solid_iterative) {
                // Component constraints leave a ragged principal IS. Keep its scalar
                // AIJ graph; an optional semantic near-nullspace is attached below.
                // Independent left/right scaling need not preserve symmetry.
                KSP inner=fine.solid_solver.get();
                EONSIM_PETSC(KSPSetType(inner,KSPGMRES));
                EONSIM_PETSC(KSPSetPCSide(inner,PC_RIGHT));
                EONSIM_PETSC(KSPSetNormType(inner,KSP_NORM_UNPRECONDITIONED));
                EONSIM_PETSC(KSPGMRESSetRestart(inner,40));
                EONSIM_PETSC(KSPSetTolerances(inner,configuration.solid_rtol,0.,PETSC_DEFAULT,200));
                EONSIM_PETSC(PCSetType(pc,PCGAMG));
                EONSIM_PETSC(PCGAMGSetType(pc,PCGAMGAGG));
            } else {
                EONSIM_PETSC(KSPSetType(fine.solid_solver.get(),KSPPREONLY));
                EONSIM_PETSC(PCSetType(pc,PCLU));
                EONSIM_PETSC(PCFactorSetMatSolverType(pc,MATSOLVERMUMPS));
            }
            EONSIM_PETSC(MatCreateVecs(fine.solid_matrix.get(),fine.solid_delta.put(),nullptr));
        }
        EONSIM_PETSC(KSPSetOperators(fine.solid_solver.get(),fine.solid_matrix.get(),fine.solid_matrix.get()));
        if(configuration.solid_iterative&&configuration.solid_near_nullspace)
            attach_solid_near_nullspace(fine);
        else EONSIM_PETSC(MatSetNearNullSpace(fine.solid_matrix.get(),nullptr));
        EONSIM_PETSC(profile_fsi_operation(fine.solid_setup_event,[&]{return KSPSetUp(fine.solid_solver.get());}));
        MatInfo info{};
        EONSIM_PETSC(MatGetInfo(fine.solid_matrix.get(),MAT_GLOBAL_SUM,&info));
        if(configuration.solid_iterative) {
            PetscReal rtol=0.;
            EONSIM_PETSC(KSPGetTolerances(fine.solid_solver.get(),&rtol,nullptr,nullptr,nullptr));
            EONSIM_PETSC(PetscPrintf(comm,"mg_solid_block rows=%" PetscInt_FMT " nnz=%.0f solver=gmres_gamg rtol=%.17g near_null_modes=%" PetscInt_FMT "\n",
                rows,info.nz_used,double(rtol),fine.solid_near_null_modes));
        } else {
            EONSIM_PETSC(PetscPrintf(comm,"mg_solid_block rows=%" PetscInt_FMT " nnz=%.0f solver=mumps\n",rows,info.nz_used));
        }
    }
    PetscErrorCode export_solid_failure(const Level& fine,Vec rhs) {
        PetscFunctionBeginUser;
        const auto name=prefix+"mg-app"+std::to_string(stats.applications)+"-level0-solid-failure.bin";
        PetscOwner<PetscViewer,PetscViewerDestroy> file;
        PetscCall(open_binary_archive(name,file.put()));
        PetscCall(ISView(fine.solid_rows.get(),file.get()));
        PetscCall(VecView(rhs,file.get()));
        PetscCall(VecView(fine.solid_delta.get(),file.get()));
        if(configuration.field_scaling) {
            for(Vec scale:{left_scale.get(),right_scale.get()}) {
                Vec solid_scale=nullptr;
                PetscCall(VecGetSubVector(scale,fine.solid_rows.get(),&solid_scale));
                const auto written=VecView(solid_scale,file.get());
                PetscCall(VecRestoreSubVector(scale,fine.solid_rows.get(),&solid_scale));
                PetscCall(written);
            }
        } else {
            PetscOwner<Vec,VecDestroy> ones;
            PetscCall(VecDuplicate(rhs,ones.put()));
            PetscCall(VecSet(ones.get(),1.));
            PetscCall(VecView(ones.get(),file.get()));
            PetscCall(VecView(ones.get(),file.get()));
        }
        PetscCall(PetscViewerDestroy(file.put()));
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    PetscErrorCode report_solid_return(Level& fine,Vec rhs,bool capture,bool failed,
                                      KSPConvergedReason reason,int failure) {
        PetscFunctionBeginUser;
        PetscOwner<Vec,VecDestroy> defect;
        PetscCall(VecDuplicate(rhs,defect.put()));
        PetscCall(MatMult(fine.solid_matrix.get(),fine.solid_delta.get(),defect.get()));
        PetscCall(VecAYPX(defect.get(),-1.,rhs));
        PetscReal bnorm=0.,rnorm=0.;
        PetscInt its=0;
        PetscCall(VecNorm(rhs,NORM_2,&bnorm));
        PetscCall(VecNorm(defect.get(),NORM_2,&rnorm));
        PetscCall(KSPGetIterationNumber(fine.solid_solver.get(),&its));
        if(failed&&(configuration.export_level_mask&1)) PetscCall(export_solid_failure(fine,rhs));
        PetscCall(PetscPrintf(comm,"%s rhs=%.17g residual=%.17g its=%" PetscInt_FMT
            " reason=%d pc_failure=%d application=%" PetscInt_FMT "\n",
            capture?"mg_solid_defect":"mg_solid_failure",
            double(bnorm),double(rnorm),its,int(reason),failure,stats.applications));
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    PetscErrorCode solid_return(Vec rhs,Vec solution,bool& valid,bool capture) {
        PetscFunctionBeginUser;
        auto& fine=levels.front();
        if(!fine.solid_solver.get()) PetscFunctionReturn(PETSC_SUCCESS);
        PetscCall(residual(0,rhs,solution,false));
        Vec block=nullptr;
        PetscCall(VecGetSubVector(fine.residual.get(),fine.solid_rows.get(),&block));
        KSP inner=fine.solid_solver.get();
        auto local_error=profile_fsi_operation(fine.solid_apply_event,[&]{
            return KSPSolve(inner,block,fine.solid_delta.get());
        });
        KSPConvergedReason local_reason=KSP_CONVERGED_ITERATING;
        PCFailedReason local_failure=PC_NOERROR;
        PC pc=nullptr;
        if(!local_error) local_error=KSPGetConvergedReason(inner,&local_reason);
        if(!local_error) local_error=KSPGetPC(inner,&pc);
        if(!local_error) local_error=PCGetFailedReason(pc,&local_failure);
        // PETSc can return a rank-local failure reason. Agree while the RHS
        // subvector is borrowed, before any rank can skip a collective.
        const int local_status[]={int(local_error),-int(local_reason),int(local_failure),-int(local_failure)};
        int status[4]{};
        PetscCallMPI(MPI_Allreduce(local_status,status,4,MPI_INT,MPI_MAX,comm));
        const auto error=static_cast<PetscErrorCode>(status[0]);
        const auto reason=static_cast<KSPConvergedReason>(-status[1]);
        const int failure=status[3]>0?-status[3]:status[2];
        const bool failed=reason<=0||failure!=PC_NOERROR;
        PetscErrorCode diagnostic=PETSC_SUCCESS;
        if(!error&&(capture||failed)) diagnostic=report_solid_return(fine,block,capture,failed,reason,failure);
        PetscCall(VecRestoreSubVector(fine.residual.get(),fine.solid_rows.get(),&block));
        PetscCall(error);
        PetscCall(diagnostic);
        if(failed) {
            valid=false;
            PetscFunctionReturn(PETSC_SUCCESS);
        }
        PetscCall(VecGetSubVector(solution,fine.solid_rows.get(),&block));
        const auto update=VecAXPY(block,1.,fine.solid_delta.get());
        PetscCall(VecRestoreSubVector(solution,fine.solid_rows.get(),&block));
        PetscCall(update);
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    std::vector<std::array<double,2>> numeric_signature(Mat matrix) const {
        PetscInt begin=0,end=0;EONSIM_PETSC(MatGetOwnershipRange(matrix,&begin,&end));
        std::vector<std::array<double,2>> signature(end-begin);
        for(PetscInt row=begin;row<end;++row) {
            PetscInt count=0;const PetscInt* columns=nullptr;const PetscScalar* values=nullptr;
            EONSIM_PETSC(MatGetRow(matrix,row,&count,&columns,&values));
            long double norm=0.;
            for(PetscInt j=0;j<count;++j) {norm+=std::abs(static_cast<long double>(values[j]));if(columns[j]==row) signature[row-begin][0]=values[j];}
            signature[row-begin][1]=static_cast<double>(norm);
            EONSIM_PETSC(MatRestoreRow(matrix,row,&count,&columns,&values));
        }
        return signature;
    }
    void prepare_divergence_reference(Mat matrix) {
        PetscInt begin=0,end=0;EONSIM_PETSC(MatGetOwnershipRange(matrix,&begin,&end));
        const auto& data=levels.front().data;
        std::vector<PetscInt> columns;
        for(PetscInt row=begin;row<end;++row) if(data.active[row-begin]&&is_pressure(data.semantics[row-begin])) {
            PetscInt count=0;const PetscInt* indices=nullptr;const PetscScalar* values=nullptr;
            EONSIM_PETSC(MatGetRow(matrix,row,&count,&indices,&values));
            if(count) columns.insert(columns.end(),indices,indices+count);
            EONSIM_PETSC(MatRestoreRow(matrix,row,&count,&indices,&values));
        }
        std::sort(columns.begin(),columns.end());columns.erase(std::unique(columns.begin(),columns.end()),columns.end());
        PetscOwner<Vec,VecDestroy> mask,halo;
        EONSIM_PETSC(MatCreateVecs(matrix,mask.put(),nullptr));
        PetscScalar* entries=nullptr;EONSIM_PETSC(VecGetArray(mask.get(),&entries));
        for(PetscInt i=0;i<end-begin;++i) entries[i]=data.active[i]&&!is_pressure(data.semantics[i])?1.:0.;
        EONSIM_PETSC(VecRestoreArray(mask.get(),&entries));
        EONSIM_PETSC(VecCreateSeq(PETSC_COMM_SELF,static_cast<PetscInt>(columns.size()),halo.put()));
        PetscOwner<IS,ISDestroy> selected;
        EONSIM_PETSC(ISCreateGeneral(PETSC_COMM_SELF,static_cast<PetscInt>(columns.size()),columns.data(),PETSC_COPY_VALUES,selected.put()));
        PetscOwner<VecScatter,VecScatterDestroy> scatter;
        EONSIM_PETSC(VecScatterCreate(mask.get(),selected.get(),halo.get(),nullptr,scatter.put()));
        EONSIM_PETSC(VecScatterBegin(scatter.get(),mask.get(),halo.get(),INSERT_VALUES,SCATTER_FORWARD));
        EONSIM_PETSC(VecScatterEnd(scatter.get(),mask.get(),halo.get(),INSERT_VALUES,SCATTER_FORWARD));
        const PetscScalar* flags=nullptr;EONSIM_PETSC(VecGetArrayRead(halo.get(),&flags));
        divergence_entries.clear();divergence_reference.clear();
        for(PetscInt row=begin;row<end;++row) if(data.active[row-begin]&&is_pressure(data.semantics[row-begin])) {
            PetscInt count=0;const PetscInt* indices=nullptr;const PetscScalar* values=nullptr;
            EONSIM_PETSC(MatGetRow(matrix,row,&count,&indices,&values));
            for(PetscInt j=0;j<count;++j) {
                const auto slot=std::lower_bound(columns.begin(),columns.end(),indices[j])-columns.begin();
                const bool primal=flags[slot]!=0.;divergence_entries.push_back(primal);
                if(primal) divergence_reference.push_back(values[j]);
            }
            EONSIM_PETSC(MatRestoreRow(matrix,row,&count,&indices,&values));
        }
        EONSIM_PETSC(VecRestoreArrayRead(halo.get(),&flags));
    }
    bool unchanged_divergence(Mat matrix) const {
        PetscInt begin=0,end=0;EONSIM_PETSC(MatGetOwnershipRange(matrix,&begin,&end));
        const auto& data=levels.front().data;
        std::size_t entry=0,value=0;bool same=true;
        for(PetscInt row=begin;row<end;++row) if(data.active[row-begin]&&is_pressure(data.semantics[row-begin])) {
            PetscInt count=0;const PetscInt* indices=nullptr;const PetscScalar* values=nullptr;
            EONSIM_PETSC(MatGetRow(matrix,row,&count,&indices,&values));
            for(PetscInt j=0;j<count;++j,++entry) {
                if(entry>=divergence_entries.size()) {same=false;continue;}
                if(divergence_entries[entry]) {
                    same=same&&value<divergence_reference.size()&&values[j]==divergence_reference[value];++value;
                }
            }
            EONSIM_PETSC(MatRestoreRow(matrix,row,&count,&indices,&values));
        }
        same=same&&entry==divergence_entries.size()&&value==divergence_reference.size();
        int changed=!same,any=0;EONSIM_PETSC(MPI_Allreduce(&changed,&any,1,MPI_INT,MPI_MAX,comm));return any==0;
    }
    double signature_drift(Mat matrix) const {
        const auto current=numeric_signature(matrix);double local=0.,global=0.;
        for(std::size_t i=0;i<current.size();++i) for(int k=0;k<2;++k) {
            const auto denominator=std::max({std::abs(current[i][k]),std::abs(hierarchy_reference[i][k]),
                current[i][1]*64.*std::numeric_limits<double>::epsilon(),std::numeric_limits<double>::min()});
            local=std::max(local,std::abs(current[i][k]-hierarchy_reference[i][k])/denominator);
        }
        EONSIM_PETSC(MPI_Allreduce(&local,&global,1,MPI_DOUBLE,MPI_MAX,comm));return global;
    }
    void bind_exact(Mat matrix) {
        PetscInt m=0,n=0,lm=0,ln=0,expected_m=0,expected_n=0,expected_lm=0,expected_ln=0;
        EONSIM_PETSC(MatGetSize(matrix,&m,&n));EONSIM_PETSC(MatGetLocalSize(matrix,&lm,&ln));
        EONSIM_PETSC(MatGetSize(source_reference.get(),&expected_m,&expected_n));
        EONSIM_PETSC(MatGetLocalSize(source_reference.get(),&expected_lm,&expected_ln));
        check(comm,m==expected_m&&n==expected_n&&lm==expected_lm&&ln==expected_ln,
              "exact fine operator has incompatible ownership or dimensions");
        PetscBool shell=PETSC_FALSE;
        EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(matrix),MATSHELL,&shell));
        exact_is_shell=shell;
        if(matrix!=exact_fine.get()) {
            EONSIM_PETSC(PetscObjectReference(reinterpret_cast<PetscObject>(matrix)));
            PetscOwner<Mat,MatDestroy> replacement;*replacement.put()=matrix;exact_fine=std::move(replacement);
        }
    }
    void update_krylov_scale(Level& level) {
        PetscInt begin=0,end=0;EONSIM_PETSC(MatGetOwnershipRange(level.matrix.get(),&begin,&end));
        PetscScalar* scale=nullptr;bool valid=true;
        EONSIM_PETSC(VecGetArray(level.krylov_scale.get(),&scale));
        for(PetscInt row=begin;row<end;++row) {
            PetscInt count=0;const PetscInt* columns=nullptr;const PetscScalar* values=nullptr;
            EONSIM_PETSC(MatGetRow(level.matrix.get(),row,&count,&columns,&values));
            double maximum=0.;
            for(PetscInt j=0;j<count;++j) {
                valid=valid&&std::isfinite(values[j]);maximum=std::max(maximum,std::abs(values[j]));
            }
            EONSIM_PETSC(MatRestoreRow(level.matrix.get(),row,&count,&columns,&values));
            scale[row-begin]=maximum>0?1./maximum:0.;
            valid=valid&&scale[row-begin]>0&&std::isfinite(scale[row-begin]);
        }
        EONSIM_PETSC(VecRestoreArray(level.krylov_scale.get(),&scale));
        check(comm,valid,"K-cycle cannot equilibrate a zero/nonfinite coarse row");
    }
    static int field(const DofKey& key) {
        if(key.kind==DofEntity::body) return 4;
        if(key.kind==DofEntity::boundary) return 5;
        if(key.quantity==DofQuantity::pressure) return 1;
        if(key.domain==DofDomain::solid) return 2;
        if(key.domain==DofDomain::mesh) return 3;
        return key.domain==DofDomain::fluid?0:6;
    }
    void equilibrate(Mat matrix,LevelData& data) {
        PetscInt begin=0,end=0;EONSIM_PETSC(MatGetOwnershipRange(matrix,&begin,&end));
        EONSIM_PETSC(MatCreateVecs(matrix,right_scale.put(),left_scale.put()));
        EONSIM_PETSC(VecDuplicate(left_scale.get(),scaled_input.put()));
        EONSIM_PETSC(VecDuplicate(right_scale.get(),scaled_output.put()));
        double local[7]{},maximum[7]{};
        for(PetscInt row=begin;row<end;++row) if(data.active[row-begin]) {
            PetscInt count=0;const PetscInt* columns=nullptr;const PetscScalar* values=nullptr;
            EONSIM_PETSC(MatGetRow(matrix,row,&count,&columns,&values));
            auto& largest=local[field(data.semantics[row-begin])];
            for(PetscInt j=0;j<count;++j) largest=std::max(largest,std::abs(values[j]));
            EONSIM_PETSC(MatRestoreRow(matrix,row,&count,&columns,&values));
        }
        EONSIM_PETSC(MPI_Allreduce(local,maximum,7,MPI_DOUBLE,MPI_MAX,comm));
        PetscScalar* scale=nullptr;bool valid=true;
        EONSIM_PETSC(VecGetArray(left_scale.get(),&scale));
        for(PetscInt i=0;i<end-begin;++i) {
            const auto magnitude=maximum[field(data.semantics[i])];
            scale[i]=data.active[i]&&magnitude>0?1./magnitude:1.;
            valid=valid&&scale[i]>0&&std::isfinite(scale[i]);
        }
        EONSIM_PETSC(VecRestoreArray(left_scale.get(),&scale));
        check(comm,valid,"field row scaling is outside representable precision");
        EONSIM_PETSC(MatDiagonalScale(matrix,left_scale.get(),nullptr));
        PetscOwner<Mat,MatDestroy> transpose;
        EONSIM_PETSC(MatTranspose(matrix,MAT_INITIAL_MATRIX,transpose.put()));
        std::fill(std::begin(local),std::end(local),0.);
        for(PetscInt row=begin;row<end;++row) if(data.active[row-begin]) {
            PetscInt count=0;const PetscInt* columns=nullptr;const PetscScalar* values=nullptr;
            EONSIM_PETSC(MatGetRow(transpose.get(),row,&count,&columns,&values));
            auto& largest=local[field(data.semantics[row-begin])];
            for(PetscInt j=0;j<count;++j) largest=std::max(largest,std::abs(values[j]));
            EONSIM_PETSC(MatRestoreRow(transpose.get(),row,&count,&columns,&values));
        }
        EONSIM_PETSC(MPI_Allreduce(local,maximum,7,MPI_DOUBLE,MPI_MAX,comm));
        EONSIM_PETSC(VecGetArray(right_scale.get(),&scale));
        for(PetscInt i=0;i<end-begin;++i) {
            const auto magnitude=maximum[field(data.semantics[i])];
            scale[i]=data.active[i]&&magnitude>0?1./magnitude:1.;
            valid=valid&&scale[i]>0&&std::isfinite(scale[i]);
            // x=R*y: coarse candidates must be R^-1 times physical modes.
            for(auto& candidate:data.candidates[i]) candidate/=scale[i];
        }
        EONSIM_PETSC(VecRestoreArray(right_scale.get(),&scale));
        check(comm,valid,"field column scaling is outside representable precision");
        EONSIM_PETSC(MatDiagonalScale(matrix,nullptr,right_scale.get()));
    }
    void prepare_restriction_weights(Level& parent) {
        if(parent.restriction_weights.get()) return;
        EONSIM_PETSC(VecDuplicate(left_scale.get(),parent.restriction_weights.put()));
        EONSIM_PETSC(VecPointwiseDivide(parent.restriction_weights.get(),right_scale.get(),left_scale.get()));
        const PetscScalar* weights=nullptr;bool valid=true;
        EONSIM_PETSC(VecGetArrayRead(parent.restriction_weights.get(),&weights));
        for(std::size_t row=0;row<parent.data.active.size();++row)
            valid=valid&&weights[row]>0&&std::isfinite(weights[row]);
        EONSIM_PETSC(VecRestoreArrayRead(parent.restriction_weights.get(),&weights));
        check(comm,valid,"physical restriction weights are outside representable precision");
    }
    static std::size_t coefficient_bytes(Mat matrix) {
        if(!matrix) return 0;
        MatInfo info{};EONSIM_PETSC(MatGetInfo(matrix,MAT_LOCAL,&info));
        return static_cast<std::size_t>(info.nz_allocated)*sizeof(PetscScalar);
    }
    void update_storage_stats() {
        stats.retained_fp64_operator_bytes=0;
        for(std::size_t i=0;i<levels.size();++i) {
            // The original fine P belongs to the outer nonlinear solver and
            // is not duplicated by this hierarchy. Count only owned extras.
            if(i>0||configuration.field_scaling)
                stats.retained_fp64_operator_bytes+=coefficient_bytes(levels[i].matrix.get());
            stats.retained_fp64_operator_bytes+=coefficient_bytes(levels[i].prolongation.get());
        }
    }
    void release_native_setup() {
        const auto before=stats.retained_fp64_operator_bytes;
        // PETSc Galerkin product metadata retains references to its operands.
        // Native refresh rebuilds setup, so symbolic product contexts can go.
        for(std::size_t i=1;i<levels.size();++i) EONSIM_PETSC(MatProductClear(levels[i].matrix.get()));
        for(std::size_t i=0;i+1<levels.size();++i) {
            release_native_fsi_smoother_setup(levels[i].smoother);
            const auto patch=query_fsi_level_smoother_stats(levels[i].smoother);
            stats.fp32_value_bytes+=patch.patches.fp32_matrix_bytes;
            levels[i].matrix=PetscOwner<Mat,MatDestroy>{};
            levels[i].prolongation=PetscOwner<Mat,MatDestroy>{};
        }
        for(std::size_t i=0;i<levels.size();++i) {
            std::vector<Candidate>().swap(levels[i].data.candidates);
            std::vector<std::vector<PetscInt>>().swap(levels[i].data.blocks);
            if(i>0) {
                std::vector<DofKey>().swap(levels[i].data.semantics);
                std::vector<unsigned char>().swap(levels[i].data.trace);
            }
        }
        update_storage_stats();
        stats.released_fp64_operator_bytes=before-stats.retained_fp64_operator_bytes;
    }
    void release_native_before_rebuild() {
        // The old numeric generation is already invalid. Retain only the fine
        // metadata needed to validate/retry refresh, and release old compact
        // matrices, patch factors, transfers and work vectors before allocating
        // replacement FP64 setup plus new FP32 storage. A construction failure
        // leaves ready=false and this metadata-only level; a later refresh can
        // safely rebuild it instead of dereferencing an empty level list.
        LevelData metadata=std::move(levels.front().data);
        coarse=PetscOwner<KSP,KSPDestroy>{};
        levels.clear();levels.emplace_back();levels.front().data=std::move(metadata);
        left_scale=PetscOwner<Vec,VecDestroy>{};right_scale=PetscOwner<Vec,VecDestroy>{};
        scaled_input=PetscOwner<Vec,VecDestroy>{};scaled_output=PetscOwner<Vec,VecDestroy>{};
        stats.levels=0;stats.transfers.clear();
        stats.fp32_value_bytes=stats.retained_fp64_operator_bytes=stats.released_fp64_operator_bytes=0;
    }
    void configure_coarse() {
        int size=1; MPI_Comm_size(comm,&size);
        PetscInt rows=0;
        EONSIM_PETSC(MatGetSize(levels.back().matrix.get(),&rows,nullptr));
        const auto requested=configuration.coarse_processes==0?static_cast<PetscInt>(size):
            std::min<PetscInt>(size,configuration.coarse_processes);
        PetscInt target=requested;
        if(configuration.coarse_rows_per_rank) {
            // Avoid a single rank on a nontrivial distributed coarse problem.
            // Use the smallest admissible communicator meeting the load target.
            const auto budget=configuration.coarse_rows_per_rank;
            const auto minimum=rows==1?1:std::min<PetscInt>(size,std::max<PetscInt>(2,1+(rows-1)/budget));
            target=minimum;
            while(size%target!=0) ++target;
        } else {
            while(target>1&&size%target!=0) --target;
        }
        stats.coarse_processes=target;
        EONSIM_PETSC(KSPCreate(comm,coarse.put()));
        const auto coarse_prefix=prefix+"monolithic_mg_coarse_";
        const auto prefer_pivoted_local_lu=[&](const std::string& sub_prefix) {
            const auto solver_option="-"+sub_prefix+"pc_factor_mat_solver_type";
            PetscBool explicit_solver=PETSC_FALSE;
            EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,solver_option.c_str(),&explicit_solver));
            char local_pc[32]="lu";
            EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,("-"+sub_prefix+"pc_type").c_str(),local_pc,sizeof(local_pc),nullptr));
            // ASM's matrices are sequential even when the coarse operator is
            // distributed. PETSc's native sparse LU has no numerical row
            // pivoting and can reject a nonsingular saddle block. Select the
            // available pivoted backend, never a shift or a smaller pivot gate.
            PetscOwner<Mat,MatDestroy> probe;
            EONSIM_PETSC(MatCreateSeqAIJ(PETSC_COMM_SELF,1,1,1,nullptr,probe.put()));
            PetscBool available=PETSC_FALSE;
            EONSIM_PETSC(MatGetFactorAvailable(probe.get(),MATSOLVERMUMPS,MAT_FACTOR_LU,&available));
            int local=available?1:0,all=0;
            EONSIM_PETSC(MPI_Allreduce(&local,&all,1,MPI_INT,MPI_MIN,comm));
            // Keep this collective unconditional: PETSc options can differ
            // by rank even when the hierarchy itself is collective.
            if(all&&!explicit_solver&&std::strcmp(local_pc,"lu")==0)
                option_default(solver_option,"mumps");
        };
        EONSIM_PETSC(KSPSetOptionsPrefix(coarse.get(),coarse_prefix.c_str()));
        EONSIM_PETSC(KSPSetOperators(coarse.get(),levels.back().matrix.get(),levels.back().matrix.get()));
        PC pc=nullptr; EONSIM_PETSC(KSPGetPC(coarse.get(),&pc));
        if(target<size) {
            EONSIM_PETSC(KSPSetType(coarse.get(),KSPPREONLY));
            EONSIM_PETSC(PCSetType(pc,PCTELESCOPE));
            EONSIM_PETSC(PCTelescopeSetReductionFactor(pc,size/target));
            EONSIM_PETSC(PCTelescopeSetIgnoreDM(pc,PETSC_TRUE));
            option_default("-"+coarse_prefix+"telescope_ksp_type",target==1?"preonly":"gmres");
            option_default("-"+coarse_prefix+"telescope_pc_type",target==1?"lu":"asm");
            option_default("-"+coarse_prefix+"telescope_sub_ksp_type","preonly");
            option_default("-"+coarse_prefix+"telescope_sub_pc_type","lu");
            if(target>1) prefer_pivoted_local_lu(coarse_prefix+"telescope_sub_");
            option_default("-"+coarse_prefix+"telescope_ksp_rtol","1e-12");
            option_default("-"+coarse_prefix+"telescope_ksp_max_it","200");
        } else if(size==1) {
            EONSIM_PETSC(KSPSetType(coarse.get(),KSPPREONLY)); EONSIM_PETSC(PCSetType(pc,PCLU));
        } else {
            EONSIM_PETSC(KSPSetType(coarse.get(),KSPGMRES));
            EONSIM_PETSC(KSPSetTolerances(coarse.get(),1e-12,PETSC_DEFAULT,PETSC_DEFAULT,200));
            EONSIM_PETSC(KSPSetNormType(coarse.get(),KSP_NORM_UNPRECONDITIONED));
            EONSIM_PETSC(PCSetType(pc,PCASM)); EONSIM_PETSC(PCASMSetOverlap(pc,1));
            option_default("-"+coarse_prefix+"sub_ksp_type","preonly");
            option_default("-"+coarse_prefix+"sub_pc_type","lu");
            prefer_pivoted_local_lu(coarse_prefix+"sub_");
        }
        EONSIM_PETSC(KSPSetFromOptions(coarse.get()));
        if(target<size) {
            PCType selected=nullptr; EONSIM_PETSC(PCGetType(pc,&selected));
            check(comm,selected&&std::strcmp(selected,PCTELESCOPE)==0,
                "coarse_processes requires PCTELESCOPE; coarse pc_type overrode the requested aggregation");
            PetscInt reduction=0; EONSIM_PETSC(PCTelescopeGetReductionFactor(pc,&reduction));
            check(comm,reduction==size/target,"coarse telescope reduction conflicts with coarse_processes");
        }
        EONSIM_PETSC(KSPSetErrorIfNotConverged(coarse.get(),PETSC_FALSE));
        EONSIM_PETSC(KSPSetUp(coarse.get()));
        EONSIM_PETSC(KSPSetReusePreconditioner(coarse.get(),PETSC_TRUE));
    }
    void report() {
        if(!configuration.report) return;
        PetscInt coarse_rows=0;
        EONSIM_PETSC(MatGetSize(levels.back().matrix.get(),&coarse_rows,nullptr));
        EONSIM_PETSC(PetscPrintf(comm,
            "pc_monolithic_mg prefix=%s levels=%" PetscInt_FMT " coarse_processes=%" PetscInt_FMT
            " single_precision=%d refreshes=%" PetscInt_FMT " hierarchy_rebuilds=%" PetscInt_FMT
            " smoother=%s field_scaling=%d fsi_candidates=%d native_fp32=%d cycle=%s"
            " max_coarse_ratio=%.17g weak_coarsening_stop_rows=%" PetscInt_FMT
            " weak_coarsening_proposed_rows=%" PetscInt_FMT " pressure_supremizers=%d"
            " saddle_point=%d divergence_preserving=%d divergence_commuting=%d distributed_aggregation=%d adaptive_hierarchy=%d"
            " reuse_hierarchy=%d matrix_free_fine=%d communication_avoiding=%d"
            " operator_complexity=%.17g interpolation_complexity=%.17g complexity_stop_rows=%" PetscInt_FMT
            " transfer_setup_generation=%" PetscInt_FMT
            " pressure_image_modes=%" PetscInt_FMT " coarse_rows_per_rank=%" PetscInt_FMT
            " coarsest_rows=%" PetscInt_FMT "\n",
            prefix.empty()?"-":prefix.c_str(),stats.levels,stats.coarse_processes,
            stats.single_precision?1:0,stats.refreshes,stats.hierarchy_rebuilds,configuration.smoother.kind.c_str(),
            stats.field_scaling?1:0,stats.fsi_candidates?1:0,stats.native_fp32?1:0,stats.k_cycle?"k":stats.w_cycle?"w":"v",
            configuration.max_coarse_ratio,stats.weak_coarsening_stop_rows,stats.weak_coarsening_proposed_rows,
            stats.pressure_supremizers?1:0,stats.saddle_point?1:0,stats.divergence_preserving?1:0,stats.divergence_commuting?1:0,
            stats.distributed_aggregation?1:0,stats.adaptive_hierarchy?1:0,stats.reuse_hierarchy?1:0,
            stats.matrix_free_fine?1:0,configuration.communication_avoiding?1:0,stats.operator_complexity,
            stats.interpolation_complexity,
            stats.complexity_stop_rows,stats.hierarchy_rebuilds,configuration.pressure_image_modes,
            configuration.coarse_rows_per_rank,coarse_rows));
        for(std::size_t i=0;i<stats.transfers.size();++i) {
            const auto& level=stats.transfers[i];
            EONSIM_PETSC(PetscPrintf(comm,
                "pc_monolithic_mg_level level=%zu rows=%" PetscInt_FMT " coarse_rows=%" PetscInt_FMT
                " spectral_modes=%" PetscInt_FMT " reproduction_error=%.17g energy_before=%.17g energy_after=%.17g"
                " pressure_supremizer_modes=%" PetscInt_FMT " pressure_paired_aggregates=%" PetscInt_FMT
                " pressure_pair_min_singular=%.17g pressure_pair_relative_change=%.17g"
                " pressure_rows=%" PetscInt_FMT " coarse_pressure_rows=%" PetscInt_FMT
                " distributed_aggregates=%" PetscInt_FMT " migrated_rows=%" PetscInt_FMT
                " divergence_constraints=%" PetscInt_FMT " divergence_nullity=%" PetscInt_FMT
                " divergence_updates=%" PetscInt_FMT " divergence_change=%.17g divergence_update_norm=%.17g"
                " divergence_commuting_defect=%.17g compatible_pressure_modes=%" PetscInt_FMT
                " saturated_pressure_aggregates=%" PetscInt_FMT
                " operator_nnz=%.0f coarse_operator_nnz=%.0f interpolation_nnz=%.0f\n",
                i,level.rows,level.coarse_rows,level.spectral_modes,level.reproduction_error,level.energy_before,level.energy_after,
                level.pressure_supremizer_modes,level.pressure_paired_aggregates,
                level.pressure_pair_min_singular,level.pressure_pair_relative_change,
                level.pressure_rows,level.coarse_pressure_rows,level.distributed_aggregates,level.migrated_rows,
                level.divergence_constraints,level.divergence_nullity,level.divergence_updates,
                level.divergence_change,level.divergence_update_norm,level.divergence_commuting_defect,
                level.compatible_pressure_modes,level.saturated_pressure_aggregates,
                level.operator_nnz,level.coarse_operator_nnz,level.interpolation_nnz));
        }
        int rank=0; MPI_Comm_rank(comm,&rank);
        EONSIM_PETSC(PetscSynchronizedPrintf(comm,
            "pc_monolithic_mg_storage rank=%d fp32_value_bytes=%zu retained_fp64_operator_bytes=%zu released_fp64_operator_bytes=%zu\n",
            rank,stats.fp32_value_bytes,stats.retained_fp64_operator_bytes,stats.released_fp64_operator_bytes));
        for(std::size_t i=0;i+1<levels.size();++i) {
            const auto smoother=query_fsi_level_smoother_stats(levels[i].smoother);
            EONSIM_PETSC(PetscSynchronizedPrintf(comm,
                "pc_monolithic_mg_smoother rank=%d level=%zu patches=%" PetscInt_FMT
                " patch_overlap=%" PetscInt_FMT " largest_patch=%" PetscInt_FMT
                " patch_rows=%" PetscInt_FMT " covered_owned_rows=%" PetscInt_FMT
                " interface_patches=%" PetscInt_FMT " factor_batches=%" PetscInt_FMT
                " numeric_factorizations=%" PetscInt_FMT " cached_factorizations=%" PetscInt_FMT
                " fp32_patches=%" PetscInt_FMT " polynomial_degree=%" PetscInt_FMT " eigenvalue_upper=%.17g"
                " expanded_patches=%" PetscInt_FMT " core_patches=%" PetscInt_FMT
                " retained_fp64_patch_bytes=%zu fp32_patch_bytes=%zu factor_bytes=%zu"
                " native_sparse_patches=%" PetscInt_FMT " native_dense_patches=%" PetscInt_FMT
                " native_index_bytes=%zu primal_rows=%" PetscInt_FMT " pressure_rows=%" PetscInt_FMT
                " schur_iterations=%" PetscInt_FMT " schur_budget=%" PetscInt_FMT " schur_applications=%" PetscInt_FMT
                " colors=%" PetscInt_FMT " color_stages=%" PetscInt_FMT " residual_products=%" PetscInt_FMT "\n",
                rank,i,smoother.patches.patches,smoother.patches.overlap,smoother.patches.largest_patch,
                smoother.patches.patch_rows,smoother.patches.covered_owned_rows,smoother.patches.interface_patches,
                smoother.patches.factor_batches,smoother.patches.numeric_factorizations,
                smoother.patches.cached_factorizations,smoother.patches.fp32_patches,
                smoother.polynomial_degree,smoother.eigenvalue_upper,smoother.patches.expanded_patches,
                smoother.patches.core_patches,smoother.patches.retained_fp64_matrix_bytes,smoother.patches.fp32_matrix_bytes,
                smoother.patches.factor_bytes,smoother.patches.native_sparse_patches,smoother.patches.native_dense_patches,
                smoother.patches.native_index_bytes,smoother.primal_rows,smoother.pressure_rows,
                smoother.schur_iterations,smoother.schur_budget,smoother.schur_applications,smoother.patches.colors,
                smoother.patches.color_stages,smoother.patches.residual_products));
        }
        EONSIM_PETSC(PetscSynchronizedFlush(comm,PETSC_STDOUT));
    }
    void refresh(Mat matrix) {
        ready=false;
        PetscInt begin=0,end=0,old_begin=0,old_end=0,n=0,old_n=0;
        EONSIM_PETSC(MatGetOwnershipRange(matrix,&begin,&end));
        EONSIM_PETSC(MatGetOwnershipRange(source_reference.get(),&old_begin,&old_end));
        EONSIM_PETSC(MatGetSize(matrix,&n,nullptr)); EONSIM_PETSC(MatGetSize(source_reference.get(),&old_n,nullptr));
        PetscObjectState current_graph=0; EONSIM_PETSC(MatGetNonzeroState(matrix,&current_graph));
        check(comm,matrix==source_reference.get()&&begin==old_begin&&end==old_end&&n==old_n&&current_graph==graph,
            "refresh changed hierarchy matrix identity, graph, ownership or dimension");
        bool same_constraints=true;
        for(PetscInt row=begin;row<end;++row) {
            PetscInt count=0; const PetscInt* columns=nullptr; const PetscScalar* values=nullptr;
            EONSIM_PETSC(MatGetRow(matrix,row,&count,&columns,&values));
            bool identity=true,diagonal=false;
            for(PetscInt j=0;j<count;++j) {
                same_constraints=same_constraints&&std::isfinite(values[j]);
                if(columns[j]==row) { diagonal=true; identity=identity&&values[j]==1.; }
                else identity=identity&&values[j]==0.;
            }
            EONSIM_PETSC(MatRestoreRow(matrix,row,&count,&columns,&values));
            same_constraints=same_constraints&&(levels.front().data.active[row-begin]!=(identity&&diagonal));
        }
        check(comm,same_constraints,"refresh changed fine constraints or supplied nonfinite coefficients");
        PetscObjectState current_numeric_state=0;
        EONSIM_PETSC(MatGetState(matrix,&current_numeric_state));
        int local_changed=current_numeric_state!=numeric_state,changed=0;
        EONSIM_PETSC(MPI_Allreduce(&local_changed,&changed,1,MPI_INT,MPI_MAX,comm));
        bool reusable=false,unchanged_coupling_reuse=false,divergence_rebuild=false;
        bool drift_rebuild=false,age_rebuild=false;
        if(configuration.reuse_hierarchy&&changed) {
            stats.hierarchy_numeric_drift=signature_drift(matrix);
            drift_rebuild=stats.hierarchy_numeric_drift>configuration.hierarchy_drift;
            age_rebuild=hierarchy_age>=configuration.hierarchy_max_age;
            reusable=!age_rebuild&&!drift_rebuild&&!adaptation_pending;
            if(configuration.divergence_commuting) {
                bool full_pressure_span=true;
                for(const auto& level:stats.transfers)
                    full_pressure_span=full_pressure_span&&level.pressure_rows==level.coarse_pressure_rows;
                if(!full_pressure_span) {
                    // With fixed L/R and typed block-diagonal transfers,
                    // unchanged fine B implies every Galerkin B is unchanged.
                    // Exact comparison includes all remote primal couplings;
                    // diagonal F/C changes alone do not invalidate closure.
                    const bool same_B=unchanged_divergence(matrix);
                    unchanged_coupling_reuse=reusable&&same_B;
                    divergence_rebuild=!same_B;
                    reusable=reusable&&same_B;
                }
            }
        }
        const bool periodic=configuration.spectral_refresh_period>0&&stats.refreshes%configuration.spectral_refresh_period==0;
        const bool must_rebuild=adaptation_pending||periodic||
            (changed&&((configuration.reuse_hierarchy&&!reusable)||
             (!reusable&&(configuration.native_fp32||configuration.field_scaling||configuration.smoother.patches.adaptive||
                          configuration.pressure_supremizers||configuration.divergence_preserving))));
        if(must_rebuild) {
            const bool adapted=adaptation_pending;
            if(adapted) {
                configuration.energy_steps=std::min<PetscInt>(3,configuration.energy_steps+1);
                configuration.spectral_modes=std::min<PetscInt>(8,configuration.spectral_modes+1);
            }
            if(configuration.native_fp32) release_native_before_rebuild();
            Hierarchy rebuilt(comm,matrix,levels.front().data.semantics,reference_coordinates,
                levels.front().data.trace,configuration,prefix,false,false);
            rebuilt.stats.applications=stats.applications;
            rebuilt.stats.level_matvecs=stats.level_matvecs;
            rebuilt.stats.zero_start_skips=stats.zero_start_skips;
            rebuilt.stats.coarse_revisits=stats.coarse_revisits;
            rebuilt.stats.coarse_solves=stats.coarse_solves;
            rebuilt.stats.coarse_iterations=stats.coarse_iterations;
            rebuilt.stats.smoother_applications=stats.smoother_applications;
            rebuilt.stats.coarse_krylov_directions=stats.coarse_krylov_directions;
            rebuilt.stats.coarse_krylov_rank_drops=stats.coarse_krylov_rank_drops;
            rebuilt.stats.coarse_krylov_rejections=stats.coarse_krylov_rejections;
            rebuilt.stats.coarse_krylov_reductions=stats.coarse_krylov_reductions;
            rebuilt.stats.coarse_krylov_max_residual_ratio=stats.coarse_krylov_max_residual_ratio;
            rebuilt.stats.matrix_free_fine_actions=stats.matrix_free_fine_actions;
            rebuilt.stats.fine_bootstrap_actions=stats.fine_bootstrap_actions;
            rebuilt.stats.hierarchy_reuses=stats.hierarchy_reuses;
            rebuilt.stats.divergence_rebuilds=stats.divergence_rebuilds+(divergence_rebuild?1:0);
            rebuilt.stats.drift_rebuilds=stats.drift_rebuilds+(drift_rebuild?1:0);
            rebuilt.stats.age_rebuilds=stats.age_rebuilds+(age_rebuild?1:0);
            rebuilt.stats.unchanged_divergence_reuses=stats.unchanged_divergence_reuses;
            rebuilt.stats.symbolic_reuses=stats.symbolic_reuses;
            rebuilt.stats.adaptive_rebuilds=stats.adaptive_rebuilds+(adapted?1:0);
            rebuilt.stats.adaptive_probes=stats.adaptive_probes;
            rebuilt.stats.batched_reduction_groups=stats.batched_reduction_groups;
            rebuilt.stats.adaptive_residual_ratio=stats.adaptive_residual_ratio;
            rebuilt.stats.hierarchy_numeric_drift=stats.hierarchy_numeric_drift;
            rebuilt.stats.refreshes=stats.refreshes+1;
            rebuilt.stats.hierarchy_rebuilds=stats.hierarchy_rebuilds+1;
            coarse=std::move(rebuilt.coarse); levels=std::move(rebuilt.levels); stats=std::move(rebuilt.stats);
            left_scale=std::move(rebuilt.left_scale);right_scale=std::move(rebuilt.right_scale);
            scaled_input=std::move(rebuilt.scaled_input);scaled_output=std::move(rebuilt.scaled_output);
            hierarchy_reference=std::move(rebuilt.hierarchy_reference);
            divergence_entries=std::move(rebuilt.divergence_entries);divergence_reference=std::move(rebuilt.divergence_reference);
            configuration=rebuilt.configuration;hierarchy_age=0;adaptation_pending=false;
            numeric_state=current_numeric_state;
            if(owner) EONSIM_PETSC(PCSetFailedReason(owner,PC_NOERROR));
            ready=true; report(); return;
        }
        if(configuration.native_fp32) {
            // An unchanged numeric generation has no FP64 setup to refresh.
            // Its compact coefficients/factors are already the exact cache.
            if(owner) EONSIM_PETSC(PCSetFailedReason(owner,PC_NOERROR));
            ready=true;++stats.refreshes;return;
        }
        if(changed&&configuration.field_scaling) {
            EONSIM_PETSC(MatCopy(matrix,levels.front().matrix.get(),SAME_NONZERO_PATTERN));
            EONSIM_PETSC(MatDiagonalScale(levels.front().matrix.get(),left_scale.get(),right_scale.get()));
            if(levels.front().restriction_form.get()) {
                EONSIM_PETSC(MatCopy(levels.front().matrix.get(),levels.front().restriction_form.get(),SAME_NONZERO_PATTERN));
                EONSIM_PETSC(MatDiagonalScale(levels.front().restriction_form.get(),levels.front().restriction_weights.get(),nullptr));
            }
        }
        for(std::size_t i=0;i+1<levels.size();++i) {
            // Re-evaluating an unchanged distributed PtAP can reorder sums at
            // deeper levels. Avoid both that roundoff churn and needless exact
            // factor-cache misses by retaining a truly unchanged generation.
            if(changed) {
                Mat next=levels[i+1].matrix.get();
                Mat form=levels[i].restriction_form.get()?levels[i].restriction_form.get():levels[i].matrix.get();
                EONSIM_PETSC(MatPtAP(form,levels[i].prolongation.get(),MAT_REUSE_MATRIX,PETSC_DEFAULT,&next));
                ++stats.symbolic_reuses;
                if(configuration.k_cycle&&i>0) update_krylov_scale(levels[i]);
            }
            refresh_fsi_level_smoother(levels[i].smoother,levels[i].matrix.get());
            if(changed&&configuration.single_precision&&(i>0||!configuration.matrix_free_fine))
                levels[i].float_matrix.update(levels[i].matrix.get());
        }
        if(changed) {
            if(configuration.solid_block_return&&levels.size()>1) setup_solid_return();
            EONSIM_PETSC(KSPSetOperators(coarse.get(),levels.back().matrix.get(),levels.back().matrix.get()));
            EONSIM_PETSC(KSPSetReusePreconditioner(coarse.get(),PETSC_FALSE));
            EONSIM_PETSC(KSPSetUp(coarse.get()));
        }
        // Numerical freshness is controlled only by the caller's refresh
        // registry. A later J change must not silently rebuild coarse factors.
        EONSIM_PETSC(KSPSetReusePreconditioner(coarse.get(),PETSC_TRUE));
        if(owner) EONSIM_PETSC(PCSetFailedReason(owner,PC_NOERROR));
        if(reusable) {++stats.hierarchy_reuses;++hierarchy_age;
            if(unchanged_coupling_reuse) ++stats.unchanged_divergence_reuses;
        }
        numeric_state=current_numeric_state; ready=true; ++stats.refreshes;
    }
    PetscErrorCode multiply(std::size_t level,Vec x,Vec y) {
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
    PetscErrorCode residual(std::size_t index,Vec rhs,Vec solution,bool zero_start) {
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
    PetscErrorCode smooth(std::size_t index,Vec rhs,Vec solution,bool& valid,bool zero_start=false) {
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
    PetscErrorCode krylov_norm(Vec vector,PetscReal* norm) {
        PetscFunctionBeginUser;
        ++stats.coarse_krylov_reductions;
        PetscCall(VecNorm(vector,NORM_2,norm));
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    PetscErrorCode krylov_dot(Vec first,Vec second,PetscScalar* product) {
        PetscFunctionBeginUser;
        ++stats.coarse_krylov_reductions;
        PetscCall(VecDot(first,second,product));
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    PetscErrorCode minimize_coarse_residual(std::size_t index,bool& valid) {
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
    PetscErrorCode probe(std::size_t index,const char* stage,Vec rhs,Vec solution) {
        PetscFunctionBeginUser;
        auto& level=levels[index];
        Vec result=level.probe_residual.get();
        PetscCall(MatMult(level.matrix.get(),solution,result));
        PetscCall(VecAYPX(result,-1.,rhs));
        const PetscScalar* entries=nullptr;
        PetscCall(VecGetArrayRead(result,&entries));
        PetscReal local[7]{},global[7]{};
        for(std::size_t i=0;i<level.data.semantics.size();++i) {
            const auto value=PetscAbsScalar(entries[i]);
            local[field(level.data.semantics[i])]+=value*value;
        }
        PetscCall(VecRestoreArrayRead(result,&entries));
        PetscCallMPI(MPI_Allreduce(local,global,7,MPIU_REAL,MPI_SUM,comm));
        for(auto& sum:global) sum=std::sqrt(sum);
        PetscCall(PetscPrintf(comm,"mg_cycle_probe prefix=%s application=%" PetscInt_FMT " level=%zu stage=%s"
            " velocity=%.16e pressure=%.16e solid=%.16e mesh=%.16e body=%.16e boundary=%.16e other=%.16e\n",
            prefix.c_str(),configuration.probe_application,index,stage,global[0],global[1],global[2],global[3],global[4],global[5],global[6]));
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    PetscErrorCode open_binary_archive(const std::string& name,PetscViewer* file) {
        PetscFunctionBeginUser;
        PetscCall(PetscViewerCreate(comm,file));
        PetscCall(PetscViewerSetType(*file,PETSCVIEWERBINARY));
        PetscCall(PetscViewerBinarySetUseMPIIO(*file,PETSC_TRUE));
        PetscCall(PetscViewerFileSetMode(*file,FILE_MODE_WRITE));
        PetscCall(PetscViewerFileSetName(*file,name.c_str()));
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    // One archive per stage, written collectively on the original communicator.
    // Its PETSc binary stream order is consumed by the frozen replay diagnostic.
    PetscErrorCode export_stage(std::size_t index,const char* stage,Vec rhs,Vec solution) {
        PetscFunctionBeginUser;
        auto& level=levels[index];
        const auto stem=prefix+"mg-app"+std::to_string(configuration.probe_application)
            +"-level"+std::to_string(index);
        PetscOwner<PetscViewer,PetscViewerDestroy> file;
        PetscCall(open_binary_archive(stem+"-"+stage+".bin",file.put()));
        if(std::strcmp(stage,"initial")==0) {
            PetscCall(MatView(level.matrix.get(),file.get()));
            if(level.prolongation.get()) PetscCall(MatView(level.prolongation.get(),file.get()));
            PetscCall(VecView(rhs,file.get()));
            PetscOwner<Vec,VecDestroy> ones;
            PetscCall(VecDuplicate(rhs,ones.put()));
            PetscCall(VecSet(ones.get(),1.));
            PetscCall(VecView(level.restriction_weights.get()?level.restriction_weights.get():ones.get(),file.get()));
            PetscCall(VecView(index==0&&configuration.field_scaling?left_scale.get():ones.get(),file.get()));
            PetscCall(VecView(index==0&&configuration.field_scaling?right_scale.get():ones.get(),file.get()));
            int rank=0;
            PetscCallMPI(MPI_Comm_rank(comm,&rank));
            PetscInt begin=0,end=0;
            PetscCall(VecGetOwnershipRange(rhs,&begin,&end));
            std::ofstream rows(stem+"-rank"+std::to_string(rank)+".tsv");
            rows<<"row\towner\tactive\tdomain\tquantity\tkind\tentity\tcomponent\tmode\tspace\tfield\n";
            for(PetscInt row=begin;row<end;++row) {
                const auto i=static_cast<std::size_t>(row-begin);
                const auto& key=level.data.semantics[i];
                rows<<row<<'\t'<<rank<<'\t'<<int(level.data.active[i])<<'\t'<<int(key.domain)<<'\t'
                    <<int(key.quantity)<<'\t'<<int(key.kind)<<'\t'<<key.entity<<'\t'<<key.component
                    <<'\t'<<key.mode<<'\t'<<key.space<<'\t'<<field(key)<<'\n';
            }
            rows.close();
            int local=rows.fail()?1:0,failed=0;
            PetscCallMPI(MPI_Allreduce(&local,&failed,1,MPI_INT,MPI_MAX,comm));
            PetscCheck(!failed,comm,PETSC_ERR_FILE_WRITE,"Cannot write MG row semantics");
        } else {
            PetscCall(VecView(solution,file.get()));
            PetscCall(VecView(level.probe_residual.get(),file.get()));
        }
        PetscCall(PetscViewerDestroy(file.put()));
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    PetscErrorCode cycle(std::size_t index,Vec rhs,Vec solution,bool& valid) {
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
    PetscErrorCode apply(PC pc,Vec input,Vec output) {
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
};
using Handle=std::shared_ptr<Hierarchy>;
PetscErrorCode apply_hierarchy(PC pc,Vec input,Vec output) {
    PetscFunctionBeginUser;
    Handle* state=nullptr; PetscCall(PCShellGetContext(pc,&state));
    PetscCall((*state)->apply(pc,input,output)); PetscFunctionReturn(PETSC_SUCCESS);
}
PetscErrorCode destroy_hierarchy(PC pc) {
    PetscFunctionBeginUser;
    Handle* state=nullptr; PetscCall(PCShellGetContext(pc,&state));
    if(state) (*state)->owner=nullptr;
    delete state; PetscFunctionReturn(PETSC_SUCCESS);
}
PetscErrorCode view_hierarchy(PC pc,PetscViewer viewer) {
    PetscFunctionBeginUser;
    Handle* state=nullptr; PetscCall(PCShellGetContext(pc,&state));
    PetscBool ascii=PETSC_FALSE;
    PetscCall(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(viewer),PETSCVIEWERASCII,&ascii));
    if(ascii) {
        const auto& stats=(*state)->stats;
        PetscCall(PetscViewerASCIIPrintf(viewer,
            "All-field monolithic FSI V-cycle: levels=%" PetscInt_FMT ", coarse MPI ranks=%" PetscInt_FMT
            ", FP32 sparse arithmetic=%d, local FP32 coefficient bytes=%zu, refreshes=%" PetscInt_FMT
            ", hierarchy rebuilds=%" PetscInt_FMT ", applications=%" PetscInt_FMT
            ", level matvecs=%" PetscInt_FMT ", zero-start skips=%" PetscInt_FMT "\n",stats.levels,stats.coarse_processes,
            stats.single_precision?1:0,stats.fp32_value_bytes,stats.refreshes,stats.hierarchy_rebuilds,stats.applications,
            stats.level_matvecs,stats.zero_start_skips));
        PetscCall(PetscViewerASCIIPushTab(viewer)); PetscCall(KSPView((*state)->coarse.get(),viewer));
        PetscCall(PetscViewerASCIIPopTab(viewer));
    }
    PetscFunctionReturn(PETSC_SUCCESS);
}
Handle* hierarchy_handle(PC pc) {
    PCType type=nullptr; EONSIM_PETSC(PCGetType(pc,&type));
    if(!type||std::strcmp(type,PCSHELL)!=0) return nullptr;
    const char* name=nullptr; EONSIM_PETSC(PCShellGetName(pc,&name));
    if(!name||std::strcmp(name,shell_name)!=0) return nullptr;
    Handle* result=nullptr; EONSIM_PETSC(PCShellGetContext(pc,&result)); return result;
}
} // namespace

void validate_monolithic_fsi_mg_options(MPI_Comm comm,const std::string& prefix) {
    const auto selected=options(comm,prefix);
    validate_interface_patch_options(comm,prefix,selected.smoother.patches);
    char type[64]{}; PetscBool set=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,("-"+prefix+"pc_type").c_str(),type,sizeof(type),&set));
    check(comm,!set||std::strcmp(type,PCSHELL)==0,"monolithic hierarchy requires its shell preconditioner");
}
void configure_monolithic_fsi_mg(MPI_Comm comm,KSP solver,Mat assembled,
    const std::vector<DofKey>& owned_semantics,
    const std::vector<std::array<double,3>>& owned_coordinates,
    const std::vector<unsigned char>& owned_interface,PcSchurUpdates* updates) {
    check(comm,updates!=nullptr,"numeric Galerkin refresh requires a persistent update registry");
    const char* prefix_ptr=nullptr; EONSIM_PETSC(KSPGetOptionsPrefix(solver,&prefix_ptr));
    const std::string prefix=prefix_ptr?prefix_ptr:"";
    validate_monolithic_fsi_mg_options(comm,prefix);
    auto state=std::make_shared<Hierarchy>(comm,assembled,owned_semantics,owned_coordinates,owned_interface,options(comm,prefix),prefix);
    PC pc=nullptr; EONSIM_PETSC(KSPGetPC(solver,&pc));
    EONSIM_PETSC(PCSetType(pc,PCSHELL)); EONSIM_PETSC(PCSetUseAmat(pc,PETSC_FALSE));
    auto handle=std::make_unique<Handle>(state);
    EONSIM_PETSC(PCShellSetContext(pc,handle.get())); EONSIM_PETSC(PCShellSetDestroy(pc,destroy_hierarchy));
    handle.release(); state->owner=pc;
    EONSIM_PETSC(PCShellSetName(pc,shell_name)); EONSIM_PETSC(PCShellSetApply(pc,apply_hierarchy));
    EONSIM_PETSC(PCShellSetView(pc,view_hierarchy));
    updates->refreshers.push_back([state](Mat matrix){state->refresh(matrix);});
}
bool set_monolithic_fsi_mg_fine_operator(PC pc,Mat exact_operator) {
    auto* state=hierarchy_handle(pc);
    if(!state||!(*state)->configuration.matrix_free_fine) return false;
    (*state)->bind_exact(exact_operator);return true;
}
bool query_monolithic_fsi_mg_stats(PC pc,MonolithicFsiMgStats& stats) {
    auto* state=hierarchy_handle(pc); if(!state) return false;
    stats=(*state)->stats; stats.smoothers.clear();
    for(std::size_t i=0;i+1<(*state)->levels.size();++i)
        stats.smoothers.push_back(query_fsi_level_smoother_stats((*state)->levels[i].smoother));
    return true;
}
KSP monolithic_fsi_mg_coarse_solver(PC pc) {
    auto* state=hierarchy_handle(pc); return state?(*state)->coarse.get():nullptr;
}
} // namespace eonsim
