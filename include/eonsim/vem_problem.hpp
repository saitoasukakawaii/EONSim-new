#pragma once
/** @file
 * @brief 单域、常系数、单位厚度的二维静态虚拟元算例。
 */
#include "eonsim/vem_mesh.hpp"
#include <filesystem>
#include <map>
#include <optional>

namespace eonsim {

enum class VemModel { poisson, plane_stress, plane_strain };

/// 点、单元和分量均从零编号。标量场仅使用分量 0。
struct VemField {
    VemModel model=VemModel::poisson;
    double conductivity=0,young=0,poisson=0;
    VemPoint source{}; ///< 常量体源或体力密度。
    std::map<std::pair<std::size_t,std::size_t>,double> dirichlet; ///< (顶点,分量) -> 规定值。
    std::map<VemEdge,VemPoint> traction; ///< 升序外边 -> k grad(u)·n 或 Cauchy 牵引向量。

    std::size_t components() const { return model==VemModel::poisson?1:2; }
};

/// 先求稳态温度，再以各单元顶点温升的算术平均加载平面应力方程。
struct VemThermal {
    VemField heat; ///< 标量导热，边界数据为 k grad(T)·n。
    double expansion=0,reference=0; ///< 线膨胀系数 (1/K) 和无热应变温度。
};

struct VemProblem {
    VemMesh mesh;
    VemField field;
    std::optional<VemThermal> thermal;
};

/// 残量为 KSP 求解后、按输入精确恢复已消元约束值之前的真实二范数。
struct VemResult {
    std::vector<double> temperature; ///< 无热耦合时为空。
    double thermal_residual=0,thermal_rhs_norm=0;
    std::vector<double> values; ///< 按顶点交错排列标量或位移，顺序同输入。
    std::vector<std::array<double,3>> cell_field; ///< 投影梯度 (x,y,0) 或面内应力 (xx,yy,xy)。
    double true_residual=0,rhs_norm=0;
    std::size_t iterations=0;
};

/// 从单份 YAML 读取完整算例，拒绝未知键和重复的边界数据。
VemProblem read_vem_problem(const std::filesystem::path& path);

/** 已初始化 PETSc 的单进程调用。验证共形性、消除零模态后组装并求解。
 * 体源按顶点平均分配，常边载荷按线性边界迹积分。失败时抛异常。
 */
VemResult solve_vem(const VemProblem& problem);

/// 将原生多边形、节点解和单元投影场写为 ASCII VTU。
void write_vem_vtu(const std::filesystem::path& path,const VemProblem& problem,const VemResult& result);

} // namespace eonsim
