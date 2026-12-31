#pragma once
/** @file
 * @brief 串行二维协调虚拟元的多边形连通性与边界。
 */

#include "eonsim/vem.hpp"
#include <set>
#include <utility>

namespace eonsim {

using VemCell = std::vector<std::size_t>;
using VemEdge = std::pair<std::size_t,std::size_t>;

/// 单元按边界次序给出从零开始的顶点下标。各单元的绕向可不同。
struct VemMesh {
    std::vector<VemPoint> points;
    std::vector<VemCell> cells;
};

struct VemGeometry {
    std::vector<VemProjection> projections; ///< 与输入单元一一对应。
    std::set<VemEdge> boundary;             ///< 外轮廓与孔洞的边，较小下标在前。
};

/** @brief 预计算单元几何并验证边连通、无重叠的共形平面网格。
 * @ingroup mhpc_numerics
 * 要求相邻单元共享完整边和顶点下标。允许孔洞和显式共线分段。
 * @throws std::runtime_error 存在无效单元、孤点、悬点、自交或非流形连接。
 */
VemGeometry prepare_vem_mesh(const VemMesh& mesh);

} // namespace eonsim
