#pragma once
/** @file
 * @brief 三维一阶协调虚拟元。参考多面体上的静态投影、体积权重和局部材料响应。
 */

#include "eonsim/hyperelastic.hpp"
#include <array>
#include <memory>
#include <vector>

namespace eonsim::vem3d {

using Vec3=std::array<double,3>;
using Face=std::vector<int>;

/// 均采用顶点位移。sfvem 固定 P2，sfvem_adaptive 按单元投影秩选择梯度阶次。
enum class Formulation { standard, sfvem, sfvem_adaptive };
struct QuadraticProjection;
struct VolumeBoundary;

/// 所有量按调用方提供的顶点、面及面内顶点顺序返回。几何可跨时间步复用。
struct CellGeometry {
    double volume=0;                                ///< 正参考体积（m³）。
    std::vector<Vec3> gradient;                      ///< 各节点基函数的平均参考梯度（1/m）。
    std::vector<double> weights;                     ///< 正体积权重（m³），乘密度即集总质量。
    std::vector<std::vector<double>> face_weights;   ///< 面环顶点的面积积分权重（m²）。
    std::vector<Vec3> normals;                       ///< 参考构形中各面的外单位法向。
    std::vector<bool> reverse;                       ///< 输入面环需反转才能按右手定则朝外。
};

/// 只计算几何和载荷权重。预分区阶段不构建高阶矩或执行投影秩检查。
CellGeometry cell_geometry(const std::vector<Vec3>& vertices,const std::vector<Face>& faces,
                           Formulation formulation);

/**
 * @brief 参考体力 value + gradient (X-origin) 对应的节点力（N），分量按行排列。
 * @pre vertices 和 faces 为经 cell_geometry 校验的同一参考单元，可含共享内面心。
 * @param[in] value 在 origin 处的参考体力（N/m³）。
 * @param[in] gradient 体力对参考坐标的导数（N/m⁴）。
 * @param[in] origin 参考坐标（m），默认为原点。
 * 在与体积权重相同的面扇上采用分片线性试函数，精确再现仿射虚位移的外力功。
 */
std::vector<Vec3> affine_body_load(const std::vector<Vec3>& vertices,const std::vector<Face>& faces,
                                   const Vec3& value,const std::array<Vec3,3>& gradient,const Vec3& origin={});

struct Projection : CellGeometry {
    int order=0;                                    ///< 梯度多项式次数，standard 为 0。
    bool mixed_pressure=false;                      ///< 单元常压力投影。可凝聚或保留独立压力。
    std::shared_ptr<const QuadraticProjection> quadratic; ///< 仅 sfvem 预计算，跨 Newton 迭代只读。
    std::shared_ptr<const VolumeBoundary> boundary;  ///< 可选的体积约束参考面环，仅用于独立压力。
    std::vector<double> complement;                  ///< 行主序 n×n 的 I-P，P 为标量仿射投影。
};

/**
 * @brief 计算多面体的一阶位移投影。面积与体积权重均精确积分一次多项式。
 * @ingroup mhpc_numerics
 * @param[in] vertices 参考构形 XYZ 坐标（m）。
 * @param[in] faces 各面为从零编号的局部顶点环，可独立选择绕向，末尾不重复首点。
 * @pre 闭合凸多面体，面为平面凸多边形。共线分段必须在邻面中同步出现。
 * sfvem_adaptive 还允许单元与各平面分别以其顶点均值为严格星心的凹多面体。
 * @param[in] formulation sfvem 要求投影应变算子的数值秩为 3n−6，n 为顶点数。
 * @param[in] max_order 自适应梯度的阶次上限，范围 1–6。
 * @param[in] mixed_pressure 仅限两种 SFVEM。检查非常数模态的偏应变与常数应变的组合秩。
 * @param[in] boundary_volume 有限变形独立压力采用闭合面扇体积，须为混合 sfvem_adaptive。
 * @param[in] min_fan_jacobian 仅限几何体积。-1 仅诊断，[0,1) 要求各扇有向体积比严格大于阈值。
 * @throws std::runtime_error 无效或数值退化的几何、拓扑、矩矩阵或投影秩不足。
 */
Projection project(const std::vector<Vec3>& vertices,const std::vector<Face>& faces,
                   Formulation formulation=Formulation::standard,int max_order=6,bool mixed_pressure=false,
                   bool boundary_volume=false,double min_fan_jacobian=-1.);

/// 内面心的位移为原角点位移算术平均值加上一个自由标量乘单位法向。
struct NormalFace {
    int center=-1;
    std::vector<int> corners; ///< 与 center 使用同一套节点编号，不含其他面心。
    Vec3 normal{};            ///< 参考单位法向。
    bool follower=false;      ///< 随动时 corners 必须按参考法向右手绕向排列。
};

/// 单个随动内面的试算状态。法向取变形后有向面积向量的单位向量。
/// x、u、du 和 out 均只含同序角点的三个分量，q 为面心法向偏移量（m）。
/// 默认构造仅供预分配。试算面积退化或状态不可表示时抛出 std::domain_error。
struct NormalKinematics {
    Vec3 normal{},displacement{};                ///< 当前单位法向及还原的面心位移。
    std::vector<std::array<double,9>> jacobian; ///< 每角点的面心位移导数，3×3 行主序。
    NormalKinematics()=default;
    NormalKinematics(const std::vector<Vec3>& x,const std::vector<Vec3>& u,double q);
    /// 面心位移沿角点增量 du 和法向增量 dq 的一阶变化。
    Vec3 push(const std::vector<Vec3>& du,double dq) const;
    /// 将面心力经映射转置累加到角点 out，返回 q 对应的力。
    double pull(const Vec3& force,std::vector<Vec3>& out) const;
    /// 固定面心力，对 pull 求方向导数。累加角点项并返回 q 项。
    double geometric(const Vec3& force,const std::vector<Vec3>& du,double dq,std::vector<Vec3>& out) const;
private:
    double offset_=0.,offset_over_twice_area_=0.;
    std::vector<Vec3> chords_;
};

/// 小网格的混合谱诊断。按连通分量排除当前确实为零模态的常压力。
struct PressureSpectrum {
    int free_dofs=0,constant_modes=0,extra_null=0;
    double beta=0; ///< 额外核存在时为 0。若所有压力都是常数基准，商空间为空。
    std::vector<double> eigenvalues; ///< 质量归一化压力 Schur 矩阵升序特征值（含零）。
};

/// 位移范数固定为参考线性混合切线的偏应变能加上平均散度平方，剪切模量取 1。
/// 压力范数取参考体积质量。displacement 和 laws 同时留空时检查参考构形。
/// 否则按完整节点位移和每个单元的材料类型检查当前体积约束导数，β 可以大于 1。
/// cells 使用整个网格的顶点编号，每顶点 fixed 的三个非零分量分别约束对应位移。
/// normal_faces 指定单法向面心，displacement 中还原的面心位移须与角点平均及法向相容。
/// 随动内面按当前位移的线性化映射限制参考度量与当前耦合块。
/// 仅用于已校验的小型网格。稠密诊断最多 128 单元、1200 个自由位移分量。
/// boundary_volume、min_fan_jacobian 的含义同 project，几何体积导数只替换当前耦合块。
/// 不施加压力基准或接触约束，不检查当前材料切线的正定性。
PressureSpectrum pressure_spectrum(const std::vector<Vec3>& points,const std::vector<std::vector<Face>>& cells,
                                   const std::vector<std::array<int,3>>& fixed,Formulation formulation,int max_order,
                                   const std::vector<Vec3>& displacement={},const std::vector<SolidLaw>& laws={},
                                   const std::vector<NormalFace>& normal_faces={},bool boundary_volume=false,
                                   double min_fan_jacobian=-1.);

struct Response {
    double energy=0;                     ///< 含稳定项的单元总应变能（J）。
    double pressure=0;                   ///< 混合离散的单元压力（Pa，压缩为正），纯位移时为 0。
    double fiber_stretch=0,sheet_stretch=0; ///< 参考体积平均的 |F f₀|、|F s₀|，无方向时均为 0。
    double jacobian=1;                   ///< 投影变形梯度行列式的参考体积平均值。
    double min_jacobian=1;               ///< 各积分点 J 的最小值。
    double min_fan_jacobian=1;           ///< 几何体积模式下以顶点均值为锥顶的最小有向体积比。
    std::array<double,9> cauchy{};         ///< 参考体积平均材料 Cauchy 应力，行主序（Pa）。
    std::vector<double> force;             ///< 位移方程内力（N），每顶点 x,y,z，独立压力模式另附一行。
    std::vector<double> tangent;           ///< 残量对未知量的导数，行主序，未请求时为空。
};

/**
 * @brief 在参考构形上求值，不提交状态，不含惯性、外载荷或通信。
 * @ingroup mhpc_numerics
 * @pre geometry 为未修改的 project 结果，位移（m）与输入顶点同序。
 * young 为正的杨氏模量（Pa），poisson 在 (-1,0.5) 内。
 * 支持小应变 linear、Neo-Hookean 及其三种体积拆分、StVK 及其修改型、
 * Mooney-Rivlin、HGO、HGO-MA、Guccione、HO 和 HO-MA。
 * @param[in] coefficients 参数化材料与固体 FEM 共用的系数，纤维方向取参考构形。
 * @note 混合模式支持 linear、三种分裂 NHK 和参数化材料，恢复压缩为正的 P0 压力。
 * @note standard 使用 young/(1+poisson) 作为稳定模量，sfvem 无附加稳定项。
 * @throws std::invalid_argument 材料参数或输入尺寸无效。
 * @throws std::domain_error 任一积分点的投影 J 非正或试算响应不可表示，可缩步重试。
 */
Response evaluate(const Projection& geometry,const std::vector<Vec3>& displacement,
                  double young,double poisson,SolidLaw law,bool tangent,
                  const SolidCoefficients& coefficients={});

/**
 * @brief 完全不可压缩 SFVEM 的位移与独立 P₀ 压力残量及切线。
 * @pre 以 mixed_pressure=true 构造投影。支持 linear、分裂 NHK 和参数化材料。
 * @param[in] pressure 本单元压力（Pa），压缩为正。young 提供 μ=E/3，独立材料系数保持原义。
 * @return 节点位移内力后接 −V〈θ〉（m³）。小应变 θ=div u，有限变形 θ=J−1。
 * 若启用 boundary_volume，最后一行为参考与当前闭合面扇体积之差。jacobian 仍为投影平均值。
 * 切线按同序排列，尺寸 (3n+1)²，压力对角为 0。energy 不计拉格朗日乘子项。
 * @throws std::domain_error 非有限压力、非正投影 J 或不可表示的试算响应。
 */
Response evaluate_incompressible(const Projection& geometry,const std::vector<Vec3>& displacement,
                                 double pressure,double young,SolidLaw law,bool tangent,
                                 const SolidCoefficients& coefficients={});

/// 完全不可压缩单元的精确切线作用，冻结状态的要求同 evaluate_incompressible。
/// 输入为节点位移增量（m）和独立压力增量（Pa）。返回相同顺序的内力增量（N）
/// 和负体积约束增量（m³），不含求解器的压力缩放，不构造单元切线矩阵。
std::vector<double> apply_incompressible_tangent(const Projection& geometry,
                                                const std::vector<Vec3>& displacement,double pressure,
                                                const std::vector<Vec3>& direction,double pressure_direction,
                                                double young,SolidLaw law,const SolidCoefficients& coefficients={});

/// 精确给定仿射基态 h = grad_X u（行主序），允许任意非仿射增量。
/// 按正交模式施加恒定材料切线。非均匀基态不可用单元平均 h 替代。
std::vector<double> apply_affine_incompressible_tangent(const Projection& geometry,
    const std::array<double,9>& h,double pressure,const std::vector<Vec3>& direction,
    double pressure_direction,double young,SolidLaw law,const SolidCoefficients& coefficients={});

/// SFVEM 冻结构形的精确切线作用，方向为每个局部顶点的位移增量。
/// 结果顺序同 Response::force，不构造单元刚度矩阵，包含凝聚压力的变化。
std::vector<double> apply_tangent(const Projection& geometry,const std::vector<Vec3>& displacement,
                                  const std::vector<Vec3>& direction,double young,double poisson,
                                  SolidLaw law,const SolidCoefficients& coefficients={});

/// 仅限 SFVEM。返回与 evaluate 一致的精确刚度对角（N/m），顺序同 Response::force。
/// 直接收缩各积分点的本构切线并计入压力凝聚，不形成单元矩阵，不含惯性及约束行替换。
/// 若提供 force，在求值成功后同时写出该状态的内力（N），省去第二次积分。
std::vector<double> tangent_diagonal(const Projection& geometry,const std::vector<Vec3>& displacement,
                                     double young,double poisson,SolidLaw law,
                                     const SolidCoefficients& coefficients={},std::vector<double>* force=nullptr);

} // namespace eonsim::vem3d
