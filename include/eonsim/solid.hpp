#pragma once
/** @file
 * @brief 标签固体及单位块基准的静载及撤载响应。 */
#include "eonsim/nonlinear_system.hpp"
#include "eonsim/mesh.hpp"
#include "eonsim/vtu.hpp"
namespace eonsim {
/** @brief 最后接受状态的标签边界观测；分量按全局笛卡尔坐标排列。
 * reference_area 为参考面积 (m²)，mean_displacement/mean_velocity 为参考面积平均 (m、m/s)。
 * reaction 为支座对固体的力 (N)：仅统计本标签位移条件指定的 constrained 分量，
 * 对 owned 节点的原始残量求和，不再乘面积。其余分量为零，不能解释为已测反力。
 * 共享同一受约束 DoF 的标签会重复包含该反力，各标签反力不可直接相加。
 */
struct SolidBoundarySummary {
    int tag=0;
    double reference_area=0;
    Point mean_displacement{},mean_velocity{},reaction{};
    Space3::Vector<bool> constrained{};
};
/// One accepted static equilibrium. Arc error is the relative radius defect.
struct SolidArcPoint {
    double load_factor,radius,displacement_rms,arc_error,strain_energy,residual;
    PetscInt iterations;
    int retries;
    double tip_displacement,reaction_x; ///< Only defined for the unit block benchmark.
};
struct SolidResult {
    NonlinearResult nonlinear;
    std::vector<SolidArcPoint> arc_path; ///< Empty for ordinary static and unload solves.
    std::vector<PointField> fields;
    std::vector<CellField> cell_fields; ///< 可选的末次接受状态体单元场，顺序与本地网格一致。
    std::vector<SolidBoundarySummary> boundaries; ///< 仅显式标签模式；所有 rank 返回相同摘要。
    Point support_reaction{}; ///< 仅标签模式；合并后的全部受约束 DoF 各计一次，单位 N。
    /// displacement_error/reaction_x/tip_displacement 仅用于未配置标签边界的单位块基准。
    double strain_energy=0,kinetic_energy=0,displacement_error=0,reaction_x=0,tip_displacement=0;
};
/// collective；所有 rank 必须传入相同的求解与输出配置。显式标签模式使用区域材料和标签边界，并规约面积均值与约束反力。
/// 省略标签边界时使用单位块基准：x=0/y=0/z=0 约束法向分量，x=1 施加均布 x 牵引。
/// 可选 load_control 只在静力平衡期间逐级施加载荷和给定位移。
/// 撤载以满载平衡为初值，支持 BE、BDF2、广义 α。无材料阻尼。
SolidResult solve_solid(MPI_Comm comm,const MeshPartition& mesh,const Config& config);
/** @brief 为柔顺度优化求解一次静力线弹性平衡。通信及配置要求同 solve_solid。
 * young_scale 是按本地体单元原序给出的有限正倍率，作用于各区域的杨氏模量。
 * 只接受显式齐次位移约束和固定参考面牵引或压力，不支持续接、随动载荷和检查点。
 * 成功后 cell_energy 按相同顺序返回积分应变能 (J)，跨 rank 求和为全局
 * strain_energy。柔顺度 C 为该全局能量的两倍，dC/dscale_e = -2 U_e / scale_e。
 */
SolidResult solve_scaled_solid(MPI_Comm comm,const MeshPartition& mesh,const Config& config,
                               const std::vector<double>& young_scale,std::vector<double>& cell_energy);
}
