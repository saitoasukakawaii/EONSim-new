#pragma once
/** @file @brief 标签边界准备、固定及随动载荷积分和流体边界通量诊断。 */
#include "eonsim/boundary_geometry.hpp"
#include "eonsim/config.hpp"
#include "eonsim/linear_system.hpp"
#include <array>
#include <iosfwd>
namespace eonsim {
// Component ordering at a global node does not depend on its incident cells.
struct FlowNode {
    static constexpr int pressure=Space3::dimension,components=pressure+1;
    template<class I> static constexpr auto dof(I n,int c=0) { return n*components+c; }
};
struct PrescribedDof { PetscInt id; double value,ramp_time; int flow_index=-1; };
using TriangleVector=NodalLayout<Tri3Topology,Space3::dimension>;
struct SurfaceLoad {
    std::array<PetscInt,12> ids{};
    std::array<double,12> residual{}; // -integral N*t dA，独立于 trial
    std::size_t boundary_index; // Index into the sorted conditions for this face's time dependence.
    int dofs=TriangleVector::dofs; ///< Only these entries participate: 9 on Tri3, 12 on Quad4.
};
struct FollowerPressureResult {
    std::array<double,12> residual{};
    std::array<double,144> tangent{}; ///< 前 dofs² 项为行主序 dR/du，未请求时全零。
};
/** 固体随动压力，正值向内。只读本 rank 的 xyz 位移和方向（含已同步的 ghost）。
 * 在当前构形积分 R_a=+factor*p*∫N_a n da，当前面退化时抛 StepRejected。
 * 仅有 3 或 4 个有效节点，顺序按参考构形的外向面定向。无通信或历史更新。
 */
struct FollowerPressureLoad {
    int dofs=0;
    std::array<PetscInt,12> ids{};
    std::array<LocalId,4> nodes{};
    std::array<Point,4> reference{}; ///< 节点相对第一个面节点的位置。
    double pressure=0;
    FollowerPressureResult evaluate(const std::vector<double>& x,double factor,bool tangent) const;
    /// 直接计算 dR/du 作用于 direction，不形成面切线矩阵。
    std::array<double,12> action(const std::vector<double>& x,const std::vector<double>& direction,double factor) const;
};
struct BoundaryMoment {
    int tag;
    LocalId node;
    double weight=0; // integral N_a
    Point outward{}; // integral n N_a
};
struct FluidDomains {
    std::vector<LocalId> node; // 本地节点（含 ghost）到全局一致的连通域序号
    std::vector<GlobalId> minimum; // 每域的最小原始节点 ID，按升序排列
    std::vector<int> open; // 有可自由变化的法向速度
};
struct FluidBoundaryPlan {
    FluidDomains domains;
    std::vector<BoundaryMoment> moments;
    std::vector<PrescribedDof> constraints; // 仅 owned DoF、已合并相交面的相同条件
    std::vector<SurfaceLoad> loads; // 本 rank 面积分，由 PETSc 向行 owner 累加
    std::vector<std::array<int,2>> domain_tags; // 可选，按域序号、边界标签排序
    std::vector<int> moment_slots; // 每个本地面矩对应的 domain_tags 下标
    std::vector<FollowerPressureLoad> followers; // 只缓存面映射，每次从候选位移恢复面积向量
};
/** @brief collective 准备：检查标签覆盖、交线约束相容及压力规范；缓存固定几何的面载荷。
 * 统一在几何层的 Tri3/Quad4 上积分面载荷和边界诊断权重。
 * 全部速度条件与规范点只由节点 owner 施加。
 * 同一节点非零速度要求值与时间 ramp 一致，不允许后读条件覆盖前者。
 * 每个法向速度封闭的连通域单独定压，逐 ramp 按节点分量通量绝对值之和的 1e-11 加仿射求值舍入界检查净通量。
 */
FluidBoundaryPlan prepare_fluid_boundaries(MPI_Comm comm,const MeshPartition& mesh,
    const AlgebraLayout& layout,const FluidConfig& config,const InitialField& initial={});
/// collective；流体/固体共用的分量约束与载荷准备。stride 为节点全场分量数。
FluidBoundaryPlan prepare_vector_boundaries(MPI_Comm comm,const MeshPartition& mesh,
    const AlgebraLayout& layout,const std::vector<FluidBoundary>& boundaries,
    int stride,bool transient,std::optional<PressureGauge> gauge=std::nullopt,bool mean_pressure=false,const InitialField& initial={});
/// Collective. The fourth slot is temperature, with no pressure or flux constraint.
/// Check that the prescribed displacement components remove all rigid modes.
FluidBoundaryPlan prepare_thermoelastic_displacements(MPI_Comm comm,const MeshPartition& mesh,
    const AlgebraLayout& layout,const std::vector<FluidBoundary>& boundaries);
/// t 是当前求解时间；稳态不应用时间 ramp。
double boundary_scale(double ramp_time,double t,bool transient);
/// 将所有边界物理参数纳入重启签名；64 位规范点 ID 分为两个精确可表示的整数。
std::vector<double> fluid_boundary_signature(const FluidConfig& config);
struct BoundarySummary { int tag; double area,flow,pressure; }; // flow 为外向体积流量，pressure 为面积平均
struct FluidDomainSummary {
    GlobalId minimum;
    bool closed;
    double volume=0,flow=0,divergence=0;
    std::vector<BoundarySummary> boundaries;
};
/// collective；只为实际出现的域与标签组合建立索引，跨接受步复用。
void prepare_fluid_domain_report(MPI_Comm comm,FluidBoundaryPlan& plan);
/// collective；只规约面积、外向流量和压力积分。请求分域结果时须先建立索引。
std::vector<BoundarySummary> summarize_fluid_boundaries(MPI_Comm comm,const FluidBoundaryPlan& plan,
    const FluidConfig& config,const std::vector<double>& state,std::vector<FluidDomainSummary>* domains=nullptr);
/// 由报告进程调用。step 为零时输出最终摘要，正数表示已接受步的历史。
void write_fluid_domain_report(std::ostream& out,const std::vector<FluidDomainSummary>& domains,
                              int step=0,double time=0);
}
