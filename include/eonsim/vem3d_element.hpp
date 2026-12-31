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

/// 两种离散均使用顶点位移。sfvem 以二次梯度投影代替代数稳定项。
enum class Formulation { standard, sfvem };
struct QuadraticProjection;

/// 所有量按调用方提供的顶点、面及面内顶点顺序返回。几何可跨时间步复用。
struct Projection {
    double volume=0;                                ///< 正参考体积（m³）。
    std::vector<Vec3> gradient;                      ///< 各节点基函数的平均参考梯度（1/m）。
    std::vector<double> weights;                     ///< 正体积权重（m³），乘密度即集总质量。
    std::vector<std::vector<double>> face_weights;   ///< 面环顶点的面积积分权重（m²）。
    std::vector<Vec3> normals;                       ///< 参考构形中各面的外单位法向。
    std::vector<bool> reverse;                       ///< 输入面环需反转才能按右手定则朝外。
    std::shared_ptr<const QuadraticProjection> quadratic; ///< 仅 sfvem 预计算，跨 Newton 迭代只读。
    std::vector<double> complement;                  ///< 行主序 n×n 的 I-P，P 为标量仿射投影。
};

/**
 * @brief 计算凸多面体的一阶投影。面积与体积权重均精确积分一次多项式。
 * @ingroup mhpc_numerics
 * @param[in] vertices 参考构形 XYZ 坐标（m）。
 * @param[in] faces 各面为从零编号的局部顶点环，可独立选择绕向，末尾不重复首点。
 * @pre 闭合凸多面体，面为平面凸多边形。共线分段必须在邻面中同步出现。
 * @param[in] formulation sfvem 要求投影应变算子的数值秩为 3n−6，n 为顶点数。
 * @throws std::runtime_error 无效或数值退化的几何、拓扑、矩矩阵或投影秩不足。
 */
Projection project(const std::vector<Vec3>& vertices,const std::vector<Face>& faces,
                   Formulation formulation=Formulation::standard);

struct Response {
    double energy=0;                     ///< 含稳定项的单元总应变能（J）。
    double jacobian=1;                   ///< 投影变形梯度行列式的参考体积平均值。
    double min_jacobian=1;               ///< 各积分点 J 的最小值。
    std::array<double,9> cauchy{};         ///< 参考体积平均材料 Cauchy 应力，行主序（Pa）。
    std::vector<double> force;             ///< 内力 dW/du（N），每个顶点依次为 x,y,z。
    std::vector<double> tangent;           ///< d(force)/du（N/m），行主序，未请求时为空。
};

/**
 * @brief 在参考构形上求值，不提交状态，不含惯性、外载荷或通信。
 * @ingroup mhpc_numerics
 * @pre geometry 为未修改的 project 结果，位移（m）与输入顶点同序。
 * young 为正的杨氏模量（Pa），poisson 在 (-1,0.5) 内。
 * 支持小应变 linear、Neo-Hookean 及其三种体积拆分、StVK 及其修改型、
 * Mooney-Rivlin、HGO、HGO-MA、Guccione、HO 和 HO-MA。
 * @param[in] coefficients 参数化材料与固体 FEM 共用的系数，纤维方向取参考构形。
 * @note standard 使用 young/(1+poisson) 作为稳定模量，sfvem 无附加稳定项。
 * @throws std::invalid_argument 材料参数或输入尺寸无效。
 * @throws std::domain_error 任一积分点的投影 J 非正或试算响应不可表示，可缩步重试。
 */
Response evaluate(const Projection& geometry,const std::vector<Vec3>& displacement,
                  double young,double poisson,SolidLaw law,bool tangent,
                  const SolidCoefficients& coefficients={});

} // namespace eonsim::vem3d
