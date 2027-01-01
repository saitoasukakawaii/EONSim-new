#pragma once
#include <cstdint>
/** @file
 * @brief 通用 assembled SNES 驱动；不依赖物理与网格。 */
#include "eonsim/linear_system.hpp"
#include <petscsnes.h>
#include <array>
#include <optional>
#include <functional>
#include <memory>
namespace eonsim {
struct FieldResidual {
    std::string name;
    PetscInt equation_rows=0,constraint_rows=0; ///< 全局 owned 行数；不计 ghost。
    double initial_rms=0,rms=0,limit=0,constraint_max=0;
    FieldTolerance tolerance;
};
struct NonlinearResult {
    std::vector<double> values, raw_residual;
    PetscInt iterations=0, linear_iterations=0;
    PetscInt domain_rejections=0; ///< 回调中被拒绝的试探残量/Jacobian 评价次数；不表示已提交时间步。
    bool solver_reused=false; ///< 本次是否复用了前一次成功调用的 SNES/KSP/PC。
    PetscInt solver_generation=0; ///< 此 NonlinearSystem 的求解器构建序号，从 1 开始。
    PetscInt jacobian_assemblies=0; ///< 本次正常完成的完整 Jacobian 装配，含起点预装配。
    PetscInt jacobian_callbacks=0; ///< SNES 请求 Jacobian 的次数，包含复用而未重装配的请求。
    PetscInt initial_jacobian_assemblies=0,initial_jacobian_reuses=0; ///< 起点预装配/首个回调复用，分别至多一次。
    PetscInt user_schur_updates=0; ///< 正常完成的 nodal USER 矩阵构建/数值刷新次数，不含 PETSc 内部 PC setup。
    PetscInt pc_refreshes=0,pc_reuses=0; ///< Adaptive policy decisions for actual linear corrections, not symbolic setup calls.
    PetscInt pc_rebuild_retries=0; ///< At most one current-PC retry after an old PC exhausted KSP iterations.
    PetscInt pc_drift_refreshes=0,pc_age_refreshes=0,pc_iteration_refreshes=0,pc_context_refreshes=0;
    PetscInt pc_matrix_probes=0,pc_deferred_probes=0; ///< Actual full matrix samples and explicitly deferred samples.
    double pc_monitor_seconds=0; ///< Rank-local diagonal/row-sum sampling and collective policy time.
    bool initial_jacobian_deferred=false; ///< 已配置会话将起点 Jacobian 交给首个正常 SNES 回调。
    PetscInt matrix_free_actions=0,assembled_pc_reuses=0;
    PetscInt diagonal_updates=0; ///< Successful vector-only preconditioner refreshes, not matrix assemblies.
    double matrix_free_seconds=0; ///< Rank-local exact directional application, including ghost/assembly.
    PetscInt matrix_free_preparations=0,matrix_free_overlapped_actions=0;
    double matrix_free_overlap_seconds=0,matrix_free_ghost_seconds=0;
    PetscInt true_residual_checks=0,true_residual_rejections=0; ///< Proposed Krylov convergence checked with the current exact operator.
    double true_residual_seconds=0;
    PetscInt inexact_linear_solves=0,recycle_projections=0,recycle_vectors=0;
    PetscInt recycle_dot_batches=0,recycle_dot_products=0,recycle_vector_creations=0;
    PetscInt deflation_vectors=0,deflation_projections=0,deflation_applications=0;
    PetscInt deflation_spectral_updates=0,deflation_operator_actions=0;
    double recycle_seconds=0;
    double residual_norm=0;
    double unsplit_residual_norm=0; ///< For block solves, full residual after all updates.
    std::vector<FieldResidual> field_residuals; ///< 所有 rank 相同；原始反力不参与字段收敛范数。
};
/** Optional local assembly split for communication/computation overlap.
 * owned is called while the forward ghost exchange is pending: it may read
 * only entries [0, layout.owned) and fixed history, and must not communicate.
 * halo follows the completed exchange and may read all local entries. Each
 * contribution belongs to exactly one phase; neither phase finalizes Vec/Mat.
 * All ranks supply both callbacks or neither. Exceptions are propagated only
 * after the pending exchange completes. The ordinary callback is the fallback.
 */
struct NonlinearAssemblyPhases {
    std::function<void(const std::vector<double>&,Vec,Mat)> owned,halo;
    /** Optional collective auxiliary-operator publication, after a successful
     * constrained Jacobian and completed ghost exchange. All ranks provide it
     * or none. It may attach preconditioning data to J, never alter J or history.
     * The callback must propagate its own local failures collectively.
     */
    std::function<void(const std::vector<double>&,Mat)> after_jacobian;
    /** Optional exact J(state)*direction. Supplying this on every rank selects
     * a MatShell operator. P uses the assembled tangent unless vector Jacobi is selected.
     * Both arrays follow layout owned+ghost order. Insert local contributions
     * into result with ADD_VALUES; do not assemble, communicate, or commit history.
     * The driver performs ghost exchange, failure propagation and identity
     * constraint rows. State is frozen at the current Newton linearization.
     * -nonlinear_matrix_free_pc_interval controls P assembly frequency within
     * a solve (default 1). The first correction in every solve always refreshes P.
     */
    std::function<void(const std::vector<double>&,const std::vector<double>&,Vec)> jacobian_action;
    /** Optional local frozen-state setup before each new exact linearization,
     * including when P is reused. It may cache quadrature coefficients, but
     * must not communicate or commit physical history. Its lifetime is this
     * solve callback; failures propagate collectively before any action.
     */
    std::function<void(const std::vector<double>&)> prepare_jacobian_action;
    /** Optional exact-action split. Supply both callbacks on all ranks or
     * neither. owned executes during the direction's forward ghost update and
     * may read only owned direction entries (the frozen state is complete).
     * halo follows the completed update. The driver always drains the exchange
     * and off-rank result stash before propagating a local kernel failure.
     * The ordinary jacobian_action remains the synchronous reference.
     */
    std::function<void(const std::vector<double>&,const std::vector<double>&,Vec)> jacobian_action_owned,jacobian_action_halo;
    /// Exact physical/time coefficient identity used only for PC reuse policy.
    std::vector<double> preconditioner_context;
    /// Physical step and time-step attempt, one-based when supplied by the driver.
    PetscInt step=0,attempt=1;
    // Opt in at the driver boundary. These identify the remaining time map and
    // essential lifting in addition to preconditioner_context and prescribed.
    std::optional<std::array<double,5>> prediction_context;
    /** Vector Jacobi only. On a P refresh replace the ordinary assembly callback.
     * Add local residual and the selected P diagonal to the two Vecs,
     * respectively, without assembly, constraints, communication or history changes.
     * The driver sums remote contributions and imposes unit constraint diagonals.
     */
    std::function<void(const std::vector<double>&,Vec,Vec)> residual_and_diagonal;
};
/** 固定代数布局的非线性存储，复用 ghost Vec、AIJ 图和本地试算缓冲。
 * 构造复制本地 layout；分区、有效编号、字段或稀疏图改变时须重新构造。
 * 构造、solve 和析构须在同一 communicator 上按相同顺序调用，且在 PetscFinalize 前析构。
 * 不保存历史或 solve 回调；不可复制、不可重入。同配置的默认 Newton 求解器及工作缓冲跨 solve 复用，
 * 但每次仍更新 Jacobian/数值 PC；配置、PETSc options、约束行改变或失败后重建求解器。
 */
class NonlinearSystem {
public:
    enum class Storage { assembled, vector_jacobi, gamg, mixed_gamg, mixed_gamg_scalar };
    /** Consume an optional assembled AIJ pattern, without duplicating its graph.
     * Supply it on all ranks or none. Its communicator, row/column ownership and
     * global sizes must match layout; all later entries (including constraint
     * diagonals) must already exist. Numeric values are cleared before assembly.
     * Without a pattern, use layout.diagonal/off_diagonal preallocation as before.
     * vector_jacobi instead stores one distributed Vec for P, with no AIJ.
     * Requires jacobian_action and residual_and_diagonal on all ranks.
     * Incompatible with a pattern, COO, split assembly and block solves.
     * gamg uses the exact shell with an AIJ preconditioner. Only P has
     * constrained columns removed, preserving symmetry for aggregation.
     * Attach block and near-null-space metadata via after_jacobian.
     * mixed_gamg uses an additive displacement GAMG / pressure mass split.
     * mixed_gamg_scalar uses scalar aggregation for heterogeneous displacement
     * rows (e.g. vertex triples and one scalar per shared face).
     * Supply an SPD displacement metric and positive diagonal pressure mass
     * in P. after_jacobian receives only the extracted displacement block.
     */
    NonlinearSystem(MPI_Comm communicator,const AlgebraLayout& layout,
                    PetscOwner<Mat,MatDestroy> pattern={},Storage storage=Storage::assembled);
    ~NonlinearSystem();
    /** Collective, once before solving. Decorate the configured PC of each
     * new matrix-free KSP session with assembled P. The callback owns its data for this
     * system's lifetime. It must preserve the operators and collective
     * failure protocol. Retained sessions reuse their installed wrapper.
     */
    void set_matrix_free_pc_wrapper(std::function<void(KSP)> install);
    /// Collective preflight of the same field tolerances and owned constraint
    /// rows used for nonlinear acceptance. Does not create SNES or evaluate a residual.
    void validate_constraints(const SolverConfig& config,const std::vector<PetscInt>& constraints) const;
    using CooRemap=std::function<void(const std::vector<std::uint32_t>&)>;
    /** Opt in to a fixed COO Jacobian before the first solve (collective, once).
     * rows/columns are global indices in contribution order, including duplicates and remote rows.
     * Each rank may supply no entries. Invalid indices/sizes fail collectively before changing the matrix.
     * Owned diagonal slots are added internally so constraint-only rows remain representable.
     * The pattern, layout and partition are immutable for this system's lifetime.
     * M5 invokes remap once before the first assembly. It maps the original
     * coordinates (including appended diagonals) into contiguous leaf slices.
     */
    void set_jacobian_coo(const std::vector<PetscInt>& rows,const std::vector<PetscInt>& columns,CooRemap remap={});
    /** Borrowed, fixed-size buffer in original or explicitly remapped COO order (nullptr when disabled).
     * During a callback with non-null Mat, fill these values instead of calling MatSetValues.
     * The driver zeros the buffer each evaluation and performs the collective COO update only
     * after all local callbacks succeed. Do not insert matrix values or call collective COO APIs
     * inside the callback. Residual Vec insertion and final constraint/reaction semantics are unchanged.
     * The pointer stays valid until destruction. Only write physical slots supplied by the plan.
     */
    PetscScalar* jacobian_coo_values() noexcept { return coo_enabled_?coo_values_.data():nullptr; }
    /** Opt in to a fixed residual COO plan before the first solve (collective, once).
     * Rows are global contribution indices, may repeat or belong to another rank,
     * and may be negative (ignored). An empty local contribution list is valid.
     * The callback then fills residual_coo_values() instead of inserting into Vec.
     * Success publishes the complete buffer collectively; failed partial buffers
     * are discarded. Constraint replacement and unprojected reactions are unchanged.
     * The driver prepares every actual callback Vec, including SNES line-search
     * work vectors, when its residual is published. Jacobian-only scratch is
     * not published and needs no COO plan. VecDuplicate is not assumed to copy
     * a COO communication plan.
     */
    void set_residual_coo(const std::vector<PetscInt>& rows);
    /// Borrowed fixed-size buffer in the original residual contribution order.
    PetscScalar* residual_coo_values() noexcept { return residual_coo_enabled_?residual_coo_values_.data():nullptr; }
    /** Collective block iteration. Both callbacks add homogeneous increments
     * to x and return linear iteration counts. The inputs are constrained J,
     * residual, x and synchronized local state. With project, advance solves
     * only predictor fields. Once converged, project updates x once and
     * replaces the projected field of r by its actual equation residual.
     * The final raw residual is always assembled at the returned state.
     */
    struct BlockIteration {
        using Update=std::function<PetscInt(Mat,Vec,Vec,const std::vector<double>&)>;
        Update advance,project;
        std::string projected_field;
    };
    NonlinearResult solve_blocks(const SolverConfig& config,const std::vector<double>& initial,
        const std::vector<PetscInt>& constraints,const std::vector<double>& prescribed,
        const std::function<void(const std::vector<double>&,Vec,Mat)>& assemble,
        const BlockIteration& iteration);
    /** 回调只插入本 rank 单元的原始贡献，不做最终装配或提交历史。
 * 输入是 owned+ghost；Mat 为 nullptr 时仅计算残量。所有方法 collective。
 * constraints 只包含 owned 行；约束替换残量行，保留其它行对约束列的导数。
 * layout.fields 在各 rank 上同名同序，须无重叠地覆盖 owned 有效行。
 * 每字段要求 rms <= atol + rtol*initial_rms，约束误差另按 constraint_tolerance 验收。
 * 初始范数取本次调用施加 prescribed 后的状态；无字段配置时尺度为 1，容差继承 config。
 * 所有正 SNES reason 都需通过最终重新装配的字段验收，否则抛 StepRejected，不返回 trial。
 * 最终一次全新原始残量先保存 owned+ghost 反力，再替换约束行做验收；两者来自同一评价。
 * assemble 抛 StepRejected 时先完成部分装配以排空远程插入，再用 SNES domain-error 协议拒绝试探点。
 * 默认 Newton 回溯线搜索可尝试较小步；最终未收敛才交给时间驱动缩步。线性/PC 故障抛普通异常。
 * 已共同传播的callback错误或StepRejected后可用相同布局重新solve；每次覆盖trial、重算初始范数和矩阵数值。
 * fatal callback引起PETSc提前返回时更换trial Vec；matrix-free还更换KSP残量RHS，
 * 隔离遗留只读锁并重新准备残量COO计划；COO矩阵/图不重建。
 * config、约束值及回调只借用到本次调用结束；约束行可变化，但必须包含在既有图中。
 * -nonlinear_reuse false 可显式使用每次新建的求解器；非默认 SNES/lagged-PC 选项保留每次新建语义。
 * 默认普通 Newton 的 Schur 会话首次配置可供首个同状态 Jacobian 回调复用，之后每次 solve
 * 从新残量开始并由 SNES 装配新的数值 Jacobian；从不跨 solve 缓存旧数值。
 * -nonlinear_initial_jacobian_reuse false 保留起点与首个回调各自装配的对照路径。
 * -solver_rank_report 开启原求解报告并附加 rank-local 阶段计时、owned/ghost 与装配计数。
 * -nonlinear_adaptive_pc enables bounded numerical PC reuse for ordinary Newton
 * with FGMRES. Every Newton Jacobian remains fresh. Per-row diagonal/absolute
 * row-sum drift, reuse age, iteration growth and changed time coefficients force
 * PC refreshes; failure invalidates the workspace. An old PC that exhausts its
 * KSP iteration budget gets one fresh-PC retry at the same accepted iterate,
 * retaining the original field acceptance limits. Missing physical context
 * permits reuse only within this solve. Optional -nonlinear_pc_probe_interval N
 * samples drift every Nth reuse opportunity (default 1). Mandatory refreshes
 * always sample, and the existing age limit and same-state retry still apply. Manual Jacobian/PC lag and EW conflict.
 * -nonlinear_lu_reuse selects verified right-preconditioned FGMRES with LU.
 * It defaults to at most 16 reuses per numerical factor and learns iteration
 * growth from the first reused correction (reference clamped to 1..4).
 * It never uses old factors as a PREONLY solution of a new Jacobian.
 * -nonlinear_inexact_newton enables bounded EW-II-style forcing based on the
 * current Newton RHS norm, with the requested KSP rtol as its lower bound.
 * Every resulting correction is checked with the current exact operator;
 * final independent physical field/constraint acceptance remains unchanged.
 * -nonlinear_step_predict_newton N seeds only correction N (one-based) of an
 * adjacent physical step, using the previous gated correction and the current
 * assembled operator. Zero disables prediction. Requires true residual checks.
 * -nonlinear_krylov_recycle N retains at most N distributed Krylov correction
 * directions across successful solves. A current-operator minimum-residual
 * projection supplies a nonzero starting guess; harmful/dependent projections
 * are discarded. It is solution-subspace recycling, not GCRO-DR or storage of
 * the complete Arnoldi basis. A failed/incompatible workspace drops the basis.
 * -nonlinear_krylov_deflation N instead enables two-level right-deflated FGMRES,
 * with current AU=C, paired projection/lifting inside every preconditioner
 * application, and bounded spectral selection of actual Krylov search vectors.
 * Image QR followed by a small SVD selects small nonzero singular responses;
 * it does not use normal equations or claim harmonic-Ritz GCRO-DR. Requires
 * ordinary fgmres, its original-operator true-residual guard, and no simultaneous
 * correction warm-start option. The underlying PC can vary with iteration.
 * Failure, layout/constraint/options changes retire all retained vectors.
 */
    NonlinearResult solve(const SolverConfig& config, const std::vector<double>& initial,
        const std::vector<PetscInt>& constraints, const std::vector<double>& prescribed,
        const std::function<void(const std::vector<double>&,Vec,Mat)>& assemble,
        const NonlinearAssemblyPhases& phases={});
private:
    MPI_Comm communicator_;
    const AlgebraLayout layout_;
    const Storage storage_;
    PetscOwner<Vec,VecDestroy> solution_,residual_,scratch_;
    PetscOwner<Vec,VecDestroy> pc_diagonal_; ///< Outlives its borrowing MatShell.
    PetscOwner<Mat,MatDestroy> matrix_;
    std::vector<double> local_trial_;
    bool coo_enabled_=false,residual_coo_enabled_=false,solve_started_=false,solving_=false;
    std::vector<PetscScalar> coo_values_;
    // Original producer numbering for opt-in native MatNest workspaces.
    std::vector<PetscInt> nest_rows_,nest_columns_;
    CooRemap coo_remap_;
    bool split_only_=false;
    std::vector<PetscInt> residual_coo_rows_;
    std::vector<PetscScalar> residual_coo_values_;
    std::vector<PetscObjectId> residual_coo_vectors_; ///< IDs only; never retains borrowed Vec handles.
    std::function<void(KSP)> pc_wrapper_;
    PetscInt solver_generation_=0;
    struct Workspace;
    std::unique_ptr<Workspace> workspace_; ///< Destroy solver/PC before the referenced matrix and vectors.
};
}
