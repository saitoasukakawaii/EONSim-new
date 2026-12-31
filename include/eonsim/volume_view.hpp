#pragma once
/** @file Non-owning first-order volume connectivity in original partition order.
 * The node range excludes unused array slots, including on mixed partitions.
 * The mesh must outlive these views. No geometry, ownership or field copies.
 */
#include "eonsim/scalar3d_element.hpp"
#include <algorithm>
#include <map>
#include <stdexcept>
#include <vector>

namespace eonsim {
struct VolumeNodes {
    const LocalId* data;
    int count;
    const LocalId* begin() const noexcept { return data; }
    const LocalId* end() const noexcept { return data+count; }
    int size() const noexcept { return count; }
    LocalId operator[](int a) const noexcept { return data[a]; }
};
struct VolumeView {
    GlobalId global_id;
    VolumeNodes nodes;
    int physical_tag;
};
inline std::size_t volume_size(const MeshPartition& mesh) noexcept {
    return mesh.general3d?mesh.cells3.size():mesh.cells.size();
}
inline VolumeView volume_cell(const MeshPartition& mesh,std::size_t e) noexcept {
    if(mesh.general3d) {
        const auto& c=mesh.cells3[e];
        return {c.global_id,{c.nodes.data(),c.vertices},c.physical_tag};
    }
    const auto& c=mesh.cells[e];
    return {c.global_id,{c.nodes.data(),Tet4Topology::nodes},c.physical_tag};
}
inline std::size_t exterior_size(const MeshPartition& mesh) noexcept {
    return mesh.general3d?mesh.faces3.size():mesh.boundary.size();
}
inline VolumeView exterior_face(const MeshPartition& mesh,std::size_t i) noexcept {
    if(mesh.general3d) {
        const auto& f=mesh.faces3[i];
        return {f.global_id,{f.nodes.data(),f.vertices},f.physical_tag};
    }
    const auto& f=mesh.boundary[i];
    return {f.global_id,{f.nodes.data(),Tri3Topology::nodes},f.physical_tag};
}
/// Triangles have a negative sentinel, never a repeated or padded node 0.
using VolumeFaceKey=std::array<LocalId,4>;
inline VolumeFaceKey volume_face_key(VolumeNodes nodes) {
    if(nodes.size()!=3&&nodes.size()!=4) throw std::invalid_argument("Invalid volume face width");
    VolumeFaceKey key{{-1,-1,-1,-1}};
    std::copy(nodes.begin(),nodes.end(),key.begin());
    std::sort(key.begin(),key.end());
    return key;
}
inline VolumeFaceKey volume_face_key(const BoundaryFace3D& face) {
    return volume_face_key({face.nodes.data(),face.vertices});
}
/// Outward cycle of a positive cell. For a simplex the face number is
/// exactly the omitted local vertex, as in the affine element kernels.
inline BoundaryFace3D volume_face(VolumeView cell,int f) {
    const auto& top=cell_topology3d(cell.nodes.size());
    BoundaryFace3D face{};
    face.vertices=top.face_vertices[f];
    for(int a=0;a<face.vertices;++a) face.nodes[a]=cell.nodes[top.face_nodes[f][a]];
    return face;
}
struct VolumeFacet { std::size_t cell; int local_face; };
/// Boundary faces and parent cells have the same owner, including at a
/// partition cut. Region membership of the rim nodes is ambiguous there.
inline std::vector<VolumeFacet> volume_boundary_incidence(const MeshPartition& mesh) {
    std::map<VolumeFaceKey,std::size_t> face_index;
    const auto count=exterior_size(mesh);
    for(std::size_t i=0;i<count;++i)
        if(!face_index.emplace(volume_face_key(exterior_face(mesh,i).nodes),i).second)
            throw std::runtime_error("Duplicate FSI boundary face");
    std::vector<VolumeFacet> result(count,{0,-1});
    for(std::size_t e=0;e<volume_size(mesh);++e) {
        const auto cell=volume_cell(mesh,e);
        const int faces=cell_topology3d(cell.nodes.size()).faces;
        for(int f=0;f<faces;++f) {
            const auto it=face_index.find(volume_face_key(volume_face(cell,f)));
            if(it==face_index.end())continue;
            auto& facet=result[it->second];
            if(facet.local_face>=0)throw std::runtime_error("Multiple local parents for FSI boundary face");
            facet={e,f};
        }
    }
    for(const auto& facet:result)if(facet.local_face<0)throw std::runtime_error("Missing local parent for FSI boundary face");
    return result;
}
template<class Work> decltype(auto) on_volume(int vertices,Work&& work) {
    switch(vertices) {
    case 4:return work(Tet4Topology{});
    case 5:return work(Pyramid5Topology{});
    case 6:return work(Prism6Topology{});
    case 8:return work(Hex8Topology{});
    default:throw std::invalid_argument("Expected Tet4, Pyramid5, Prism6 or Hex8");
    }
}
/// Reverse the local chart when the legacy piston reflects its solid in x.
/// These involutions preserve all edges, including Prism6 and Pyramid5.
inline int reflected_vertex(int vertices,int a) {
    if(vertices==8) return a^1;
    if(vertices==6&&a>=3) return a==3?3:9-a;
    const int opposite=vertices==5?3:2;
    return a==1?opposite:(a==opposite?1:a);
}
} // namespace eonsim
