#pragma once
/** @file
 * @brief 三维虚拟元多面体网格、节点数据及其 MPI 分区。
 */
#include "eonsim/linear_system.hpp"
#include "eonsim/vem3d_element.hpp"

#include <array>
#include <vector>

namespace eonsim::vem3d {

/// 每个节点均按 x、y、z 排列。共享节点的集中力、接触面积和质量只由 owner 使用一次。
struct Node {
    Vec3 x{},load{},velocity{},fixed{};
    std::array<int,3> mask{};       ///< 非零分量使用 fixed 中规定的位移。
    double contact_area=0;          ///< 参考构形上的节点接触面积（m²）。
    double mass=0;                  ///< 节点集总质量（kg），静力时可为零。
};

/// 根进程输入。每个单元的面环索引均为从零起始的原始全局节点编号。
struct Mesh {
    std::vector<Node> nodes;
    std::vector<std::vector<Face>> cells;
};

struct Cell {
    int id=0;                       ///< 从零起始的原始单元编号。
    std::vector<int> nodes;         ///< 按原始节点编号升序排列，值是 Partition::nodes 的下标。
    std::vector<Face> faces;        ///< 各面环索引指向本单元的 nodes，保留输入面序和绕向。
};

struct Partition {
    std::vector<Node> nodes;        ///< 前 layout.owned/3 个为 owned，其余为本地单元使用的 ghost。
    std::vector<int> ids;           ///< 与 nodes 同序的原始全局节点编号。
    std::vector<Cell> cells;        ///< 每个单元仅分给一个进程。
    AlgebraLayout layout;           ///< 按自由度计数，local_to_global[3*i+c] 对应本地节点 i 的分量 c。
};

/**
 * @brief 在 comm 上集体分配三维多面体单元和位移代数布局。
 * @ingroup mhpc_parallel
 * @param[in] root 仅在 rank 0 读取。几何和拓扑已校验，所有节点均被单元引用。
 * @return 独立拥有的本地网格。节点归属某个入射单元所在进程。每个 owned 行的
 * AIJ 列数包括所有入射单元的耦合，含其他进程贡献。允许零单元、零行。
 * @throws std::runtime_error 输入编号或通信计数越界时，在全部进程上报告失败。
 */
Partition distribute(MPI_Comm comm,const Mesh& root);

} // namespace eonsim::vem3d
