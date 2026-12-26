#pragma once
/** @file
 * @brief 固定网格不可压流：标签边界或内置单位通道基准。 */
#include "eonsim/nonlinear_system.hpp"
#include "eonsim/fluid_boundary.hpp"
#include "eonsim/mesh.hpp"
#include "eonsim/vtu.hpp"
namespace eonsim {
/// Integrated powers [W] at the last accepted equation stage (not necessarily
/// the endpoint). Boundary powers are positive into the fluid. Advection is
/// the volume integral of rho cp u.grad(T), not an outlet enthalpy estimate.
struct HeatBalance {
    double storage=0,advection=0,source=0,natural=0,dirichlet=0;
    double defect() const { return storage+advection-source-natural-dirichlet; }
};
struct FluidResult {
    NonlinearResult nonlinear;
    std::vector<PointField> fields;
    std::vector<BoundarySummary> boundaries;
    std::vector<FluidDomainSummary> domains; ///< 仅 -fluid_domain_report，按最小原始节点 ID 排序。
    double inlet_flow=0,outlet_flow=0,pressure_drop=0,velocity_error=0,divergence=0;
    std::optional<HeatBalance> heat;
};
/// collective，支持 Tet4、Pyramid5、Prism6 和 Hex8 的共形混合网格。
/// 检查模式仅报告准备好的离散计划，返回空结果。启用 fluid.heat 时以收敛速度
/// 计算温度场（temperature，K），流动和传热都成功后才推进时间和写检查点。
FluidResult solve_fluid(MPI_Comm comm,const MeshPartition& mesh,const Config& config);
}
