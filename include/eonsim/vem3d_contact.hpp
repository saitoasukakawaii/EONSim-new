#pragma once
/** @file
 * @brief 三维点面罚接触、增量库仑摩擦及其局部一致切线。
 */

#include "eonsim/vem3d_element.hpp"

namespace eonsim::vem3d {

struct Law {
    double penalty=0;                ///< 正法向罚刚度（N/m³）。
    double friction=0;               ///< 非负库仑摩擦系数。
    double tangential_penalty=0;     ///< 切向罚刚度（N/m³），有摩擦时必须为正。
};

struct History {
    Vec3 elastic{};                  ///< 已接受构形中的切向弹性位移，全局 XYZ 分量（m）。
};

struct Hit {
    bool inside=false;               ///< 正交投影落在主三角形内或其边上。无限平面恒为真。
    bool sliding=false;              ///< 本次增量触发库仑圆盘返回。
    double gap=0;                    ///< 有符号法向间隙（m），负值表示穿入。
    double normal_force=0,tangential_force=0; ///< 从节点法、切向合力的模（N）。
    double energy=0,dissipation=0;    ///< 当前储能和本增量的塑性滑移耗散（J）。
    History history;                 ///< 候选历史，脱开或投影在面外时为零。
    std::array<double,12> force{};     ///< 真实接触外力（N），节点优先，每节点 [x,y,z]。
    std::array<double,144> tangent{};  ///< d(force)/d(now)（N/m），12×12 行主序。
};

/**
 * @brief 移动三角形上的法向接触和随面转动的切向弹簧。
 * @ingroup mhpc_numerics
 * @param[in] now 当前试算坐标（m）。节点 0 为从节点，节点 1 至 3 依右手外法向排序。
 * @param[in] before 上次接受的坐标（m），节点及顺序与 now 相同。
 * @param[in] committed 上次接受的切向弹簧，不在本函数内提交或修改。
 * @param[in] area 从节点的正参考面积权重（m²）。
 * @param[in] law 单边法向罚律和库仑摩擦参数。
 * @param[in] tangent 为真时求当前投影和粘滑分支内的一致导数，否则矩阵为零。
 * @throws std::domain_error 主三角形退化或试算量非有限。
 * @throws std::invalid_argument 面积权重或材料参数无效。
 */
Hit triangle_contact(const std::array<Vec3,4>& now,const std::array<Vec3,4>& before,
                     const History& committed,double area,const Law& law,bool tangent);

/// 固定无限平面，允许区域 unit_normal·x >= offset。沿用 triangle_contact 的
/// 历史、面积及导数约定，仅使用第一个节点的行和列，矩阵行跨度仍为 12。
Hit plane_contact(const Vec3& now,const Vec3& before,const History& committed,double area,
                  const Law& law,const Vec3& unit_normal,double offset,bool tangent);

} // namespace eonsim::vem3d
