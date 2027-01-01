#pragma once
/** @file
 * @brief 分布式 PETSc 代数对象、装配和线性求解。 */

#include "eonsim/config.hpp"
#include "eonsim/dof_semantics.hpp"
#include <petscksp.h>
#include <array>
#include <string>
#include <map>
#include <type_traits>
#include <utility>
#include <vector>
#include <stdexcept>

namespace eonsim {
/// Collective numerical failure; input/setup API errors retain runtime_error.
struct LinearSolveFailure : std::runtime_error { using std::runtime_error::runtime_error; };

static_assert(std::is_same<PetscScalar, double>::value,
              "EONSim currently requires a real, double-precision PETSc build");

void check_petsc(PetscErrorCode error, const char* operation);
#define EONSIM_PETSC(operation) ::eonsim::check_petsc((operation), #operation)

template<class T, PetscErrorCode (*Destroy)(T*)>
class PetscOwner {
public:
    PetscOwner() = default;
    ~PetscOwner() { if (value_) (void)Destroy(&value_); }
    PetscOwner(const PetscOwner&) = delete;
    PetscOwner& operator=(const PetscOwner&) = delete;
    PetscOwner(PetscOwner&& other) noexcept : value_(std::exchange(other.value_,nullptr)) {}
    PetscOwner& operator=(PetscOwner&& other) noexcept {
        if(this!=&other) {
            if(value_) (void)Destroy(&value_);
            value_=std::exchange(other.value_,nullptr);
        }
        return *this;
    }
    T get() const { return value_; }
    T* put() { return &value_; }
private:
    T value_ = nullptr;
};

struct LinearResult {
    std::vector<double> values;
    PetscInt iterations = 0;
    double true_residual = 0.0;
    double rhs_norm = 0.0;
    double relative_tolerance = 0.0;
    double absolute_tolerance = 0.0;
    double nonzeros = 0.0;
    std::string reason;
    std::string ksp_type;
    std::string pc_type;
};

/** @brief 本 rank 的代数布局；local_to_global 先 owned 后 ghost。
 * @ingroup mhpc_parallel
 * diagonal/off_diagonal 包含远程单元写入本地行所需的完整稀疏图计数；
 * 向 NonlinearSystem 转移已建好的矩阵时可留空，不再从完整图反查计数。
 * fields 中的 IS 只列本 rank owned 全局编号，不复制全部场。
 */
struct AlgebraLayout {
    PetscInt owned = 0, global = 0, begin = 0;
    std::vector<PetscInt> local_to_global, diagonal, off_diagonal;
    std::map<std::string, std::vector<PetscInt>> fields; ///< Physical acceptance, never PC recipes.
    std::vector<DofKey> owned_semantics; ///< Optional, in owned storage order; layout-local namespace.
    /// True trace membership of each independent owned representative. Empty
    /// means unavailable; no coordinate/rank heuristic may infer an interface.
    std::vector<unsigned char> owned_interface;
    /** Optional physical reference positions in the same owned row order as
     * owned_semantics, never current ALE coordinates or ghost copies. A producer
     * using a mapped reference domain must apply that map before solver setup.
     * Vertex P1 rows carry their canonical representative's point; non-geometric
     * body/boundary rows carry a finite zero placeholder, not a physical point.
     * Consumers must use DofKey::kind/space/mode to decide geometric eligibility.
     * Empty metadata is valid for algebra-only layouts and non-geometric PCs.
     */
    std::vector<std::array<double,3>> owned_reference_coordinates;
    PetscInt nodal_width=0; ///< Uniform node-major width, zero for mixed or algebra-only layouts.
    bool ale_elasticity=false; ///< FSI mesh operator couples components through strain, not scalar Laplacians.
};

/** @brief assembled AIJ 线性系统；不依赖网格或物理核。
 * @ingroup mhpc_numerics
 * 构造、constrain 和 solve 是 communicator 上的 collective；add 为本地插入。
 * 单元贡献仅插入一次，PETSc 完成远程 row owner 累加；返回值包含同步后的 ghost。
 */
class LinearSystem {
public:
    /// Fixed for the session. Symmetric systems default to CG, the other
    /// modes to GMRES. Only general applies row equilibration and checks
    /// both scaled and physical residuals. The nonsymmetric mode keeps the
    /// original equations. Kind and PETSc prefix must agree across ranks.
    enum class OperatorKind { symmetric, general, nonsymmetric, spd=symmetric };
    using Operator=OperatorKind;
    LinearSystem(MPI_Comm communicator, const AlgebraLayout& layout,
                 OperatorKind kind=OperatorKind::symmetric, std::string prefix={});
    /** Collective opt-in for successive nonsingular systems on this layout.
     * refresh updates the same AIJ storage without caching numerical data.
     * save retains the operator for later RHS updates. reuse requests the
     * identical unconstrained operator, falling back to save on a cache miss
     * or a change of constrained rows on any rank. Rows must be sorted,
     * distinct and owned. Values may change, including on remote columns.
     * Returns true on a hit. Submit all loads in either case. On a miss
     * submit the complete matrix as well. Then call constrain and solve.
     * Starting over after abandoned insertions, invalid constraints or a
     * constant-nullspace solve creates fresh storage on all ranks. Only a
     * successfully solved, unchanged nonsingular operator can be a hit.
     * Ordinary one-shot calls that omit this method retain no solver.
     */
    enum class Assembly { refresh, save, reuse };
    bool begin_assembly(Assembly update, const std::vector<PetscInt>& fixed);
    void add(PetscInt count, const PetscInt* dofs, const double* stiffness, const double* load);
    void constrain(const std::vector<PetscInt>& dofs, const std::vector<double>& values);
    /// Collective, after constrain({},{}). Verify compatibility, attach a
    /// constant nullspace and remove roundoff only; never repair incompatible loads.
    void constant_nullspace(double compatibility_tolerance);
    LinearResult solve(const SolverConfig& config, bool full_diagnostics);
private:
    MPI_Comm communicator_;
    AlgebraLayout layout_;
    OperatorKind kind_;
    std::string prefix_;
    PetscOwner<Mat, MatDestroy> matrix_;
    PetscOwner<Vec, VecDestroy> rhs_, solution_, work_;
    PetscOwner<Vec, VecDestroy> row_scale_;
    void equilibrate();
    // Only the original constrained columns are needed for a new lifting.
    PetscOwner<Mat, MatDestroy> lifting_;
    PetscOwner<Vec, VecDestroy> boundary_;
    PetscOwner<KSP, KSPDestroy> solver_;
    std::vector<PetscInt> fixed_;
    std::string options_;
    double relative_=0, absolute_=0;
    int iterations_=0;
    enum class Phase { empty, inserting, assembled, singular, cached };
    Phase phase_=Phase::empty;
    bool persistent_=false, save_=false, reuse_=false;
    void reset_storage();
};

} // namespace eonsim
