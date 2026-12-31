#pragma once
/** @file
 * @brief 三维虚拟元多面体网格、节点数据及其 MPI 分区。
 */
#include "eonsim/linear_system.hpp"
#include "eonsim/vem3d_element.hpp"

#include <array>
#include <map>
#include <vector>

namespace eonsim::vem3d {

/// 每个节点均按 x、y、z 排列。共享节点的集中力、接触面积和质量只由 owner 使用一次。
struct Node {
    Vec3 x{},load{},velocity{},fixed{};
    std::array<int,3> mask{};       ///< 非零分量使用 fixed 中规定的位移。
    double contact_area=0;          ///< 参考构形上的节点接触面积（m²）。
    double mass=0;                  ///< 节点集总质量（kg），静力时可为零。
    int contact_master=0;           ///< 主面节点标记，包含当前没有从节点候选的面。
};

/// 每个从节点一条。保留候选主面的输入顺序和各面沿外法向的绕向。
struct Candidate {
    int slave=0;
    std::vector<Face> masters;
};

/// 参考构形中的分区材料。密度仅用于输入阶段的质量集总。
struct Material {
    SolidLaw law=SolidLaw::neo_hookean;
    double young=0,poisson=0,density=0;  ///< Pa、无量纲、kg/m³。
    SolidCoefficients coefficients{};
};

/// 根进程输入。单元和接触候选均使用从零起始的原始全局节点编号。
struct Mesh {
    std::vector<Node> nodes;
    std::vector<std::vector<Face>> cells;
    std::vector<Candidate> contacts;
    std::vector<Material> materials; ///< 与 cell_materials 同为空时使用 Options 中的均匀材料。
    std::vector<int> cell_materials; ///< 与 cells 同序，值为 materials 的零基下标。
};

struct Cell {
    int id=0;                       ///< 从零起始的原始单元编号。
    std::vector<int> nodes;         ///< 按原始节点编号升序排列，值是 Partition::nodes 的下标。
    std::vector<Face> faces;        ///< 各面环索引指向本单元的 nodes，保留输入面序和绕向。
    int material_id=0;              ///< 输入材料编号，分区后保持不变。均匀材料使用 0。
};

struct Partition {
    std::vector<Node> nodes;        ///< 依次为 owned、本地单元 ghost 和仅用于接触的 ghost。
    std::vector<int> ids;           ///< 与 nodes 同序的原始全局节点编号。
    std::vector<Cell> cells;        ///< 每个单元仅分给一个进程。
    AlgebraLayout layout;           ///< 按自由度计数，local_to_global[3*i+c] 对应本地节点 i 的分量 c。
    int cell_nodes=0;               ///< 本地单元使用的节点前缀长度，含全部 owned，用于网格输出。
    std::vector<Candidate> contacts; ///< 仅在从节点 owner 上保存。所有编号均为本地 nodes 的下标。
    std::map<int,Material> materials; ///< 仅包含本分区单元所用的材料表条目。
};

/**
 * @brief 在 comm 上集体分配三维多面体单元和位移代数布局。
 * @ingroup mhpc_parallel
 * @param[in] root 仅在 rank 0 读取。几何和拓扑已校验，所有节点均被单元引用。
 * @return 独立拥有的本地网格。节点归属某个入射单元所在进程。每个 owned 行的
 * AIJ 列数包括所有入射单元和每组从节点与单个候选主面的耦合，含其他进程贡献。
 * 接触不改变节点所有权。允许零单元、零行。
 * @throws std::runtime_error 输入编号或通信计数越界时，在全部进程上报告失败。
 */
Partition distribute(MPI_Comm comm,const Mesh& root);

} // namespace eonsim::vem3d
