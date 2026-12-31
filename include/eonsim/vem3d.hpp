#pragma once
/** @file
 * @brief 独立的三维固体虚拟元求解器。与固体 FEM 共用材料与代数后端。
 */
#include "eonsim/vem3d_partition.hpp"
#include <filesystem>
#include <functional>

namespace eonsim::vem3d {

struct Plane {
    Vec3 normal{};                   ///< 指向允许区域的单位法向。
    double offset=0,penalty=0;       ///< n·x >= offset (m)，面罚刚度 (N/m³)。
    double friction=0,tangential_penalty=0; ///< 库仑系数与单位面积切向刚度 (N/m³)。
};

struct Options {
    SolidLaw law=SolidLaw::neo_hookean; ///< law、young、poisson、coefficients 用于均匀材料。
    double young=0,poisson=0,dt=0;   ///< Pa、无量纲、秒。dt=0 表示比例静力加载。
    Plane contact;
    int steps=1,max_iterations=40,output_interval=0;
    double search_distance=0;       ///< 正值启用可变形主面，给出两侧总运动上限 (m)。
    SolidCoefficients coefficients{};
    Formulation formulation=Formulation::standard; ///< 全网格采用同一梯度投影。
    int max_order=6;               ///< sfvem_adaptive 的逐单元投影阶数上限，范围 1 至 6。
    bool mixed_pressure=false;     ///< SFVEM 单元常压力，默认对有限体积模量局部凝聚。
    bool boundary_volume=false;   ///< 有限变形独立压力约束闭合面扇包围的体积。
    double min_fan_jacobian=-1.; ///< 几何体积模式的最小扇体积比下限，-1 仅诊断。
    bool incompressible=false;    ///< 静力混合 SFVEM，保留每个单元的独立拉格朗日乘子。
    int internal_face_nodes=0;   ///< 分区前按原始内面追加的全局共享位移节点数。由 read_case 填写。
    bool normal_enrichment=false; ///< 内面心仅保留相对角点平均位移的一个法向分量。
    bool follower_enrichment=false; ///< normal_enrichment 的随动形式，单位法向由当前角点面积向量确定。
    bool pressure_history=false;   ///< 单进程小网格，输出所有已接受步的压力谱。
    int pressure_pin=-1;          ///< 仅压力常数不定时指定置零的原始单元编号，-1 不指定。
    bool matrix_free=false;        ///< SFVEM 使用精确 Jacobian 作用，含当前接触分支。
    bool matrix_free_overlap=false; ///< 独立压力 MatShell 在前向增量通信期间计算纯本地单元。
    bool gamg=false;               ///< 位移块平滑聚合。独立压力用质量块，可与静态接触联用。
    bool jacobi=false;             ///< 仅限 matrix_free。true 只计算并归约切线对角，默认保留组装 P。
};

struct Problem {
    Options options;
    Partition mesh;
    std::vector<NormalFace> normal_faces; ///< 本地涉及的共享面，使用分区节点下标，含 ghost。
};

/// 单进程小网格。空位移检查参考态，否则用还原后的节点 xyz 和实际材料类型计算体积导数。
PressureSpectrum case_pressure_spectrum(const Problem& problem,const std::vector<double>& displacement={});

struct PressureRank {
    int components=0;     ///< 内面连通分量数。
    int constant_modes=0; ///< 实际支承下的独立常压力零模态数。
    int rank=0;           ///< 参考构形散度耦合块的行秩，不计 pressure_pin。
};

/// 单进程、完整富集网格。验证每个共享面心的非零反向通量并检查各连通体的常压力。
/// 不组装全局矩阵。不计算 inf-sup 常数或加载后状态的秩。条件不满足时抛出异常。
PressureRank enriched_pressure_rank(const Problem& problem);

struct Step {
    int index=0;
    PetscInt iterations=0,linear_iterations=0,rejections=0;
    double time=0,residual=0,min_j=0; ///< 静力的 time 为载荷因子。
    double strain=0,kinetic=0,contact_energy=0,contact_force=0;
    int active_nodes=0;
    int sliding_nodes=0;
    double friction_force=0,friction_dissipation=0; ///< 从节点切向力模之和 (N)，本步耗散 (J)。
    // 分区局部顺序（含 ghost），节点场按 XYZ 排列，约束以外的反力为零。
    std::vector<double> displacement,velocity,acceleration,reaction,contact;
    std::vector<double> jacobian,cauchy; ///< 参考体积平均 J 及行主序的 3×3 应力 (Pa)。
    std::vector<double> boundary_jacobian; ///< 几何体积比 V/V₀，仅在 boundary_volume 时填充。
    std::vector<double> min_fan_jacobian; ///< 几何体积模式下各单元最小有向扇体积比。
    double min_j_fan=1.;                ///< 几何体积模式下所有单元和面扇的最小体积比。
    std::vector<double> min_jacobian;    ///< 各单元参考积分点上的最小 J。
    std::vector<int> projection_order;   ///< 各单元的实际梯度投影阶数。
    std::vector<double> pressure;        ///< 单元压力（Pa），受压为正，未启用时为零。
    double pressure_mean=0.;             ///< 指定 pressure_pin 时的全域参考体积加权平均压力（Pa）。
    PetscInt pressure_dofs=0;           ///< 全局独立压力未知量个数，凝聚时为零。
    double volume_constraint=0;        ///< 独立压力时全局最大单元平均体积约束绝对值。
    PetscInt matrix_free_actions=0;       ///< 本步实际调用的矩阵自由 Jacobian 作用次数。
    PetscInt diagonal_updates=0;         ///< 本步成功刷新分布式 Jacobi 对角的次数。
    /// 各单元按参考体积平均的物理伸长 |F f₀| 和 |F s₀|，无纤维时为零。
    std::vector<double> fiber_stretch,sheet_stretch;
};

/// 集体调用。仅 rank 0 解析和校验 YAML，返回各进程自己的单元、节点和代数布局。
Problem read_case(MPI_Comm comm,const std::filesystem::path& input);

/**
 * @brief 求解三维固体静力或隐式动力学，返回末次收敛步。
 * @ingroup mhpc_numerics
 * @pre PETSc 已初始化，problem 来自此通信域上的 read_case 或等价分区。
 * @param[in] accepted 各 rank 一致调用，局部、只读、不可包含通信。引用仅本次有效。
 * @throws std::runtime_error 输入错误、集体求解失败或步未收敛。失败步不传给 accepted。
 */
Step solve(MPI_Comm comm,const Problem& problem,
           const std::function<void(const Step&)>& accepted={});

/// 集体调用。写出各 rank 的 VTU、PVTU 索引、步历史 CSV 以及可选时间序列 PVD。
void run(MPI_Comm comm,const Problem& problem,const std::filesystem::path& output);

} // namespace eonsim::vem3d
