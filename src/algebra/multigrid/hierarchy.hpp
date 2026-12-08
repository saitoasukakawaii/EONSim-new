#pragma once
// Private persistent hierarchy. Members keep their original declaration and
// destruction order; collective setup/refresh/apply are called by the adapter.
#include "data.hpp"
#include "../fsi_mg_options.hpp"
#include "eonsim/native_float_sparse.hpp"
#include <memory>

namespace eonsim::fsi_mg_detail {
struct Level {
    bool exported=false;
    PetscOwner<IS,ISDestroy> solid_rows;
    PetscOwner<Mat,MatDestroy> solid_matrix;
    PetscOwner<MatNullSpace,MatNullSpaceDestroy> solid_near_nullspace;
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
        bool emit_report=true,bool keep_coordinates=true);
    PetscOwner<MatNullSpace,MatNullSpaceDestroy> build_solid_near_nullspace(const Level& fine);
    void setup_solid_return();
    PetscErrorCode export_solid_failure(const Level& fine,Vec rhs);
    PetscErrorCode report_solid_return(Level& fine,Vec rhs,bool capture,bool failed,
                                      KSPConvergedReason reason,int failure);
    PetscErrorCode solid_return(Vec rhs,Vec solution,bool& valid,bool capture);
    std::vector<std::array<double,2>> numeric_signature(Mat matrix) const;
    void prepare_divergence_reference(Mat matrix);
    bool unchanged_divergence(Mat matrix) const;
    double signature_drift(Mat matrix) const;
    void bind_exact(Mat matrix);
    void update_krylov_scale(Level& level);
    static int field(const DofKey& key);
    void equilibrate(Mat matrix,LevelData& data);
    void prepare_restriction_weights(Level& parent);
    static std::size_t coefficient_bytes(Mat matrix);
    void update_storage_stats();
    void release_native_setup();
    void release_native_before_rebuild();
    void configure_coarse();
    void report();
    void refresh(Mat matrix);
    PetscErrorCode multiply(std::size_t level,Vec x,Vec y);
    PetscErrorCode residual(std::size_t index,Vec rhs,Vec solution,bool zero_start);
    PetscErrorCode smooth(std::size_t index,Vec rhs,Vec solution,bool& valid,bool zero_start=false);
    PetscErrorCode krylov_norm(Vec vector,PetscReal* norm);
    PetscErrorCode krylov_dot(Vec first,Vec second,PetscScalar* product);
    PetscErrorCode minimize_coarse_residual(std::size_t index,bool& valid);
    PetscErrorCode probe(std::size_t index,const char* stage,Vec rhs,Vec solution);
    PetscErrorCode open_binary_archive(const std::string& name,PetscViewer* file);
    PetscErrorCode export_stage(std::size_t index,const char* stage,Vec rhs,Vec solution);
    PetscErrorCode cycle(std::size_t index,Vec rhs,Vec solution,bool& valid);
    PetscErrorCode apply(PC pc,Vec input,Vec output);
};
} // namespace eonsim::fsi_mg_detail
