#pragma once
/** @file
 * @brief 单体活塞 FSI 的界面消元和分布式有效编号。 */
#include "eonsim/mesh.hpp"
#include "eonsim/linear_system.hpp"
#include "eonsim/weighted_constraint.hpp"
#include <stdexcept>
namespace eonsim {
/** Contiguous physical components of one node that a cell equation can read or test.
 * A solid-side interface velocity still maps to the same reduced column as the
 * fluid trace. The single-mesh elastic benchmark evaluates both kernels on a cell.
 * Only active vertices participate in trial, test and tangent slot arithmetic.
 */
struct FsiCellComponents {
    static constexpr int max_dofs=Hex8Topology::nodes*ElasticComponents::components;
    int first,count,nodes;
    constexpr FsiCellComponents(int offset,int width,std::size_t vertices=Tet4Topology::nodes)
        : first(offset),count(width),nodes(static_cast<int>(vertices)) {
        if(vertices!=Tet4Topology::nodes && vertices!=Pyramid5Topology::nodes &&
           vertices!=Prism6Topology::nodes && vertices!=Hex8Topology::nodes)
            throw std::invalid_argument("Invalid FSI cell node count");
        if(first<0 || count<1 || first>ElasticComponents::components-count)
            throw std::invalid_argument("Invalid FSI component range");
    }
    constexpr int index(int node,int component) const { return node*count+component-first; }
    constexpr int dofs() const { return nodes*count; }
};
inline FsiCellComponents fsi_cell_components(int components,const FsiDomains* domains,int tag,
                                             std::size_t vertices=Tet4Topology::nodes) {
    if(components!=ElasticComponents::components && (domains || components!=AleComponents::components))
        throw std::invalid_argument("Invalid FSI nodal component count");
    if(!domains) return {0,components,vertices};
    if(tag==domains->solid_region) return {ElasticComponents::structure_offset,Space3::dimension,vertices};
    return {0,AleComponents::components,vertices};
}
/** One physical slot's affine trial map and independent test-row projection.
 * x_slot = trial_weight*q[local] + lifting; test_row=-1 discards its equation.
 * The mapping is fixed during one Newton solve. Kernel-internal time derivatives
 * are not part of this map and must not be multiplied twice.
 */
struct ReducedSlot {
    PetscInt column=-1,local=-1,test_row=-1;
    double trial_weight=0,lifting=0;
    const WeightedConstraint<PetscInt>* stencil=nullptr;
    bool discard_test=false;
    double expand(const std::vector<double>& q) const {
        if(stencil)return lifting+trial_weight*stencil->value(q);
        return lifting+(local<0?0:trial_weight*q.at(local));
    }
    template<class F> void trial(F&& f) const {
        if(stencil)stencil->each([&](const auto& t){f(t.column,t.weight*trial_weight);});
        else if(column>=0)f(column,trial_weight);
    }
    template<class F> void test(F&& f) const {
        if(discard_test)return;
        if(stencil)stencil->each([&](const auto& t){f(t.column,t.weight);});
        else if(test_row>=0)f(test_row,1.);
    }
};
/** Oriented Tri3 on a coordinate plane. Existing cell validity checks protect face orientation.
 * The two edges are stored in cyclic tangential coordinates so their signed determinant
 * gives the normal component of the outward area vector, positive or negative.
 */
struct PlanarOutletFace {
    Tri3Topology::Nodal<LocalId> nodes;
    std::array<double,2> edge1,edge2;
    struct Geometry {
        double weight; ///< Integral of one linear trace basis times the signed unit normal component.
        Tri3Topology::Nodal<std::array<double,2>> gradient; ///< d weight / d node tangential displacement.
    };
    Geometry geometry(const std::vector<double>& state,int components,int normal_axis) const;
};
/// On a moving bilinear quadrilateral each test function has its own
/// signed area moment and derivative. The four moments need not be equal.
struct PlanarOutletQuad {
    std::array<LocalId,4> nodes;
    std::array<std::array<double,2>,4> reference;
    struct Geometry {
        std::array<double,4> weight{};
        std::array<std::array<std::array<double,2>,4>,4> gradient{};
    };
    Geometry geometry(const std::vector<double>& state,int components,int normal_axis) const;
};
/** Global port pressure and distributed outward-velocity surface integral. */
struct OutletTrace {
    PetscInt pressure=-1,local=-1;
    std::vector<std::pair<std::size_t,double>> flux_weights; ///< Stationary trace weights by physical velocity slot.
    int normal_axis=-1;
    std::vector<PlanarOutletFace> moving_faces; ///< Owned in-plane triangles with current area and consistent tangent.
    std::vector<PlanarOutletQuad> moving_quads;
};
struct ReducedLayout {
    AlgebraLayout algebra;
    /** Assembled zero AIJ with physical cell/port dependencies and owned diagonals.
     * Transfer ownership to NonlinearSystem before solving. The graph includes
     * remote contributions and is independent of current ALE coordinates/dt.
     * Dense numerical insertion may omit zeros; every nonzero must be in this graph.
     */
    PetscOwner<Mat,MatDestroy> jacobian_pattern;
    int components=AleComponents::components;
    // 每个节点前七分量 [u,v,w,p,dm_x,dm_y,dm_z]；弹性模式另加三个结构速度分量。
    // global/local 给出有效全局/本地编号，界面别名共享对应编号。
    // -1 表示恒定零；刚体界面自由度共享 body，dm_x 的链式系数由时间步给出。
    std::vector<PetscInt> global,local;
    std::vector<bool> interface_nodes; ///< Shared trace, owned+ghost mesh node order.
    std::vector<bool> mesh_interface_nodes; ///< Projected mode: only the fluid slave trace has mesh lifting.
    std::vector<WeightedConstraint<PetscInt>> weighted;
    std::vector<unsigned char> weighted_slots;
    bool is_mesh_trace(std::size_t i) const {
        return (mesh_interface_nodes.empty()?interface_nodes.at(i/components):mesh_interface_nodes.at(i/components))&&
            AleComponents::is_mesh(static_cast<int>(i%components));
    }
    bool needs_ghost(std::size_t i) const {
        return !weighted_slots.empty()&&weighted_slots.at(i)?weighted.at(i).needs_ghost(algebra.owned):local.at(i)>=algebra.owned;
    }
    ReducedSlot slot(std::size_t i,double displacement_from_velocity,double interface_lifting=0) const {
        const bool mesh_trace=is_mesh_trace(i);
        if(!weighted_slots.empty()&&weighted_slots.at(i))
            return {global.at(i),local.at(i),mesh_trace?-1:global.at(i),mesh_trace?displacement_from_velocity:1.,
                mesh_trace?interface_lifting:0.,&weighted.at(i),mesh_trace};
        return {global.at(i),local.at(i),mesh_trace?-1:global.at(i),
                local.at(i)<0?0:(mesh_trace?displacement_from_velocity:1),mesh_trace?interface_lifting:0};
    }
    PetscInt body=-1,body_local=-1;
    std::vector<OutletTrace> outlets; ///< Same sorted tag order as FsiDomains::rcr_outlets.
};
/// collective；只交换 ghost 编号和 rank 计数，稀疏图通过 PETSc 分布式预分配器装配。
/// build_pattern=false leaves the matrix/counts empty for a caller-provided COO plan.
/// reduced_pc selects the frozen-geometry P graph; never use it for an exact assembled J.
/// coupled_mesh retains all nine mesh-to-mesh component pairs in either graph.
ReducedLayout make_rigid_fsi_layout(MPI_Comm comm,const MeshPartition& mesh,bool build_pattern=true,bool reduced_pc=false,bool coupled_mesh=false);
/// 共形弹性块：额外节点分量 [vs_x,vs_y,vs_z]，界面流体/网格映射到同节点结构速度。
ReducedLayout make_elastic_fsi_layout(MPI_Comm comm,const MeshPartition& mesh,bool build_pattern=true,bool reduced_pc=false,bool coupled_mesh=false);
/// 独立双域联合网格，inactive 分量消元，界面共享结构速度。
ReducedLayout make_dual_fsi_layout(MPI_Comm comm,const MeshPartition& mesh,const FsiDomains& domains,bool build_pattern=true,bool reduced_pc=false,bool coupled_mesh=false);
}
