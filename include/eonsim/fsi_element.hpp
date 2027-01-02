#pragma once
/** @file
 * @brief 活塞 FSI 的局部流体/ALE 残量，参考网格扩展不产生物理界面力。 */
#include "eonsim/fluid_element.hpp"
#include "eonsim/meshopt_ale_kernels.hpp"
#include <memory>
namespace eonsim {
/// Fixed during Newton: massless linear elasticity on X + accepted_displacement.
struct FsiStepMeshElasticity {
    FsiStepMeshElasticity(const Tet4Topology::Nodal<Point>& reference,
                          const Tet4Vector::State<double>& accepted,double poisson);
    Tet4Vector::State<double> accepted_displacement;
    Tet4Vector::Matrix<double> stiffness{};
    // Accepted-geometry gradients and reference-weighted Lamé parameters, used
    // to freeze the same operator in compact form for matrix-free actions.
    Tet4Topology::Nodal<Point> gradients;
    double weighted_lambda, weighted_mu;
};
/// Accepted configuration is immutable through retries of a physical step.
struct FsiStepMeshHyperelastic {
    FsiStepMeshHyperelastic(const Tet4Topology::Nodal<Point>& reference,
        const Tet4Vector::State<double>& accepted,double poisson,double power,double min_relative_volume);
    Tet4Vector::State<double> accepted_displacement;
    Tet4Geometry accepted_geometry;
    meshopt::AleMaterial material;
    double weight_power; ///< Exponent in E=(V_ref/V_accepted)^power for history derivatives.
};
struct FsiElementData {
    /// 固定参考坐标、几何与 Laplace 矩阵一次构造；trial ALE 坐标不修改这些缓存。
    explicit FsiElementData(const Tet4Topology::Nodal<Point>& coordinates);
    /// Frozen reference-domain tensor diffusion; same mesh unknowns and sparsity.
    FsiElementData(const Tet4Topology::Nodal<Point>& coordinates,
                   const Space3::Tensor<double>& diffusion,double coefficient);
    const Tet4Topology::Nodal<Point> reference;
    const Tet4Geometry reference_geometry;
    const Tet4Scalar::Matrix<double> mesh_stiffness;
    /// 时间参考（BE为accepted，BDF2为两层历史重建）；fluid.dt为有效步长。
    /// previous_mesh使用同一映射，保证界面离散网格速度与结构速度一致。
    Tet4Flow::State<double> previous_fluid{};
    Tet4Topology::Nodal<Point> previous_mesh{};
    /// Optional caller-owned step data. previous_mesh still defines ALE transport.
    const FsiStepMeshElasticity* step_mesh_elasticity=nullptr;
    const FsiStepMeshHyperelastic* step_mesh_hyperelastic=nullptr;
    std::vector<Tri3Topology::Nodal<int>> inlet_faces;
    /// Pressure on these faces comes from the port unknown. Only backflow is assembled here.
    std::vector<Tri3Topology::Nodal<int>> rcr_backflow_faces;
    FluidParameters fluid;
    /// Positive time (s) selects current regular-Tet4 cell metric coefficients, differentiated in Newton.
    double regular_metric_dt=0;
    /// Positive physical step selects svFSI's four-point grad-div coefficient.
    /// Its reference origin is the fourth local vertex, unlike regular Tet4.
    double svfsi_grad_div_dt=0;
    bool residual_vms=false; ///< Four-point residual VMS with the reference-simplex metric.
    double mesh_dt=0; ///< 正值指定网格位移到stage速度的链分母；0沿用fluid.dt（BE/BDF2）。
    /// Optional nodal displacement-to-velocity denominators for mixed wall/interior ALE cells.
    Tet4Topology::Nodal<double> node_mesh_dt{};
    double mesh_velocity_dt(int a) const {
        if(node_mesh_dt[a]>0) return node_mesh_dt[a];
        return mesh_dt>0?mesh_dt:fluid.dt;
    }
    double inlet_pressure=1;
    double backflow_stabilization=0; ///< Relative normal backflow on faces with prescribed pressure.
};
/// 节点优先 [ux,uy,uz,p,dmx,dmy,dmz]，无约束投影，无通信或历史写入。
Tet4Ale::State<double> fsi_element_residual(const FsiElementData& data,const Tet4Ale::State<double>& state);
/** Frozen-state partials: reference velocity/mesh displacement, actual
 * accepted geometry and stiffening of the incremental mesh law, and fixed tau.
 * Pressure-reference columns are identically zero. The caller applies the
 * time map and, for the legacy history-dependent tau, its coefficient chain.
 */
struct FsiElementHistory {
    Tet4Ale::Matrix<double> reference{},accepted_mesh{};
    Tet4Ale::State<double> tau{};
};
FsiElementHistory fsi_element_history(const FsiElementData&,const Tet4Ale::State<double>&);
struct FsiElementResult {
    Tet4Ale::State<double> residual{};
    Tet4Ale::Matrix<double> tangent{};
};
/// 常黏度、固定稳定化且无回流面时使用解析流体和 ALE 块，含逐节点网格速度导数。
/// 变黏度、当前度量或回流面保留 24 个速度/ALE 导数方向，残差 VMS 保留全部 28 个方向。
/// 网格方程与压力面积块单独计算。
/// 无共享可写状态，可对不同单元并行求值；调用方独占各返回结果，材料/历史输入在求值期间只读。
/// Direct AVX2 seeding is for interior VMS cells with passive history only.
bool fsi_direct_vms_available() noexcept;
FsiElementResult fsi_element_direct_vms(const FsiElementData& data,const Tet4Ale::State<double>& state);
// Worker-private, contiguous Tet4Ale::dofs squared entries.
Tet4Ale::State<double> fsi_element_into(const FsiElementData&,const Tet4Ale::State<double>&,double*,bool);
FsiElementResult fsi_element(const FsiElementData& data,const Tet4Ale::State<double>& state);
/// Same physical residual; P freezes current geometry/ALE transport while
/// differentiating all u/p coefficients. Cell fluid/ALE entries are absent.
FsiElementResult fsi_element_reduced_preconditioner(const FsiElementData& data,const Tet4Ale::State<double>& state);
/// 解析体积/梯度导数与固定宽度前向链式传播；包含几何、网格速度和压力面积。
Tet4Ale::Matrix<double> fsi_element_tangent(const FsiElementData& data,const Tet4Ale::State<double>& state);
/** Exact directional derivative J(state)*direction, without storing the element
 * tangent. One forward AD lane includes current geometry, ALE velocity, pressure,
 * stabilization and moving traction area. No finite-difference step or history mutation.
 */
Tet4Ale::State<double> fsi_element_action(const FsiElementData& data,
    const Tet4Ale::State<double>& state,const Tet4Ale::State<double>& direction);
/** Frozen Newton quadrature data. Only residual VMS stores a dense tangent.
 * geometry, primitive gradients, transport, strong residual and metric factors.
 * Rebuild whenever state, history, material or time coefficients change, even
 * when the assembled preconditioner is reused. No history ownership or MPI.
 */
struct FsiElementLinearization {
    static constexpr int coefficient_count=135;
    std::shared_ptr<const Tet4Ale::Matrix<double>> vms_tangent;
    std::array<double,coefficient_count> coefficients{};
    bool mesh_elasticity=false;
    // Allocate compact factors only for the opt-in nonlinear mesh law.
    std::shared_ptr<const SolidElementLinearization> mesh_hyperelastic;
    struct BackflowPoint { int quadrature; Point relative; double flux; };
    struct Face {
        Tri3Topology::Nodal<int> nodes;
        Point edge1{},edge2{},area_vector{};
        double factor=0,backflow_factor=0;
        std::vector<BackflowPoint> backflow;
    };
    std::vector<Face> faces;
};
FsiElementLinearization fsi_prepare_action(const FsiElementData& data,const Tet4Ale::State<double>& state);
Tet4Ale::State<double> fsi_element_action(const FsiElementLinearization& data,const Tet4Ale::State<double>& direction);
/** Batch 1..ActionLanes::width independent cells using SoA arithmetic; supports unequal material,
 * geometry and time coefficients. Output does not alias directions or caches.
 * Pressure face actions use their cached signed edges after the volume batch.
 * Return true for a packed volume evaluation, false for a scalar fallback.
 */
bool fsi_element_action_batch(const FsiElementLinearization* const* data,
    const Tet4Ale::State<double>* directions,Tet4Ale::State<double>* result,std::size_t count);
/// 中心差分参考，仅用于导数/性能对照；默认求解使用解析几何与前向链式导数。
Tet4Ale::Matrix<double> fsi_element_tangent_fd(const FsiElementData&,const Tet4Ale::State<double>&);

}
