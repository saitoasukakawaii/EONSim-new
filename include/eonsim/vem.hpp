#pragma once
/** @file
 * @brief 一阶协调虚拟元的多边形投影与静态单元刚度。仅作本地运算。
 */

#include <array>
#include <cstddef>
#include <vector>

namespace eonsim {

using VemPoint = std::array<double,2>;

/// 按输入顶点顺序存储。位移的每个分量使用同一标量投影。
struct VemProjection {
    double area=0;                      ///< 正面积，m²。
    std::vector<VemPoint> gradient;     ///< 第 j 个顶点基函数的单元平均梯度，1/m。
    std::vector<VemPoint> offset;       ///< 顶点相对顶点算术平均位置的坐标，m。
    bool counterclockwise=false;        ///< 输入顶点是否按逆时针排列。

    VemPoint kernel_offset{}; ///< 多边形可见核内点相对于首顶点的坐标，m。

    /// 仿射投影 P 的第 i 行第 j 列，常数项由投影前后顶点均值相等确定。
    double projector(std::size_t i,std::size_t j) const;
};

/**
 * @brief 用直边上的线性迹计算常梯度投影，不剖分单元。
 * @ingroup mhpc_numerics
 * @param[in] vertices 参考 XY 坐标（m），沿边界顺时针或逆时针排列，不重复首点。
 * @pre 简单星形多边形，允许同向共线边和凹角，要求可见核有非零内域。
 * @throws std::runtime_error 几何不满足上述条件，或面积、边长、可见核在
 *     双精度下不可分辨。面积须可表示为有限规格化数。
 */
VemProjection vem_projection(const std::vector<VemPoint>& vertices);

/**
 * @brief 返回 -div(k grad u) 的 n×n 行主序刚度，顶点单标量，k 为正常数。
 * @ingroup mhpc_numerics
 * @pre geometry 为 vem_projection 的未修改结果。按单位厚度，内部残量为 K u。
 * 稳定项为 k (I-P)^T (I-P)，不对仿射场增加能量。
 */
std::vector<double> vem_poisson(const VemProjection& geometry,double conductivity);

/**
 * @brief 各向同性小变形静力刚度，单位厚度，内部残量为 K u。
 * @ingroup mhpc_numerics
 * @pre geometry 为 vem_projection 的未修改结果，Young 模量（Pa）为正，
 *     三维泊松比在 (-1,0.5) 内。plane_stress 为真时用平面应力，否则用平面应变。
 * @return 2n×2n 行主序矩阵，每个顶点依次排列 [ux,uy]（m）。各分量独立
 *     使用 2μ (I-P)^T (I-P) 稳定项，不提供近不可压锁定消除。
 */
std::vector<double> vem_elasticity(const VemProjection& geometry,double young,
                                   double poisson,bool plane_stress);

/**
 * @brief 由投影位移梯度 gradient[分量][空间方向] 计算常应力（Pa）。
 * @ingroup mhpc_numerics
 * @return [σxx, σyy, σxy]，使用与 vem_elasticity 相同的本构和参数范围。
 * @throws std::runtime_error 材料无效，梯度或计算结果非有限。
 */
std::array<double,3> vem_stress(const std::array<VemPoint,2>& gradient,double young,
                                double poisson,bool plane_stress);

} // namespace eonsim
