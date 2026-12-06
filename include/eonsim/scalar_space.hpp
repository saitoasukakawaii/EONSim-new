#pragma once
/** @file Borrowed views of the existing two-dimensional nodal scalar spaces. */
#include "eonsim/mesh.hpp"
#include "eonsim/scalar_element.hpp"
#include "eonsim/scalar_p2_space.hpp"
#include <cstddef>

namespace eonsim {
/// Contiguous cell or trace DoFs in the source space's local owned+ghost order.
/// This view owns no storage and is valid only while that source is unchanged.
class ScalarDofView {
public:
    ScalarDofView(const LocalId* data,std::size_t size) : data_(data),size_(size) {}
    const LocalId* data() const noexcept { return data_; }
    std::size_t size() const noexcept { return size_; }
    LocalId operator[](std::size_t index) const noexcept { return data_[index]; }
    const LocalId* begin() const noexcept { return data_; }
    const LocalId* end() const noexcept { return data_+size_; }
private:
    const LocalId* data_;
    std::size_t size_;
};

/** A scalar field on either the mesh's P1/Q1 vertices or an existing Tri3/P2
 * entity space. Geometry always belongs to MeshPartition; P2 midpoint field
 * points are not geometry vertices. Construction does not renumber, communicate,
 * copy a field or extend the supported element combinations.
 *
 * The caller keeps the referenced partition and optional P2 space alive and
 * unchanged. Cell and boundary indices use the partition's existing order;
 * local field indices are owned first, then ghosts. Validation of imported
 * partition/space storage remains in the existing preparation/read path.
 */
class ScalarSpace2D {
public:
    explicit ScalarSpace2D(const MeshPartition& mesh) noexcept : mesh_(&mesh) {}
    ScalarSpace2D(const MeshPartition& mesh,const ScalarP2Space& space) noexcept
        : mesh_(&mesh),p2_(&space) {}

    const MeshPartition& mesh() const noexcept { return *mesh_; }
    bool quadratic() const noexcept { return p2_!=nullptr; }
    /// Original entity metadata, used by the algebra adapter without copying it.
    const ScalarP2Space* p2_space() const noexcept { return p2_; }
    std::size_t size() const noexcept { return p2_?p2_->points.size():mesh_->nodes.size(); }
    std::size_t owned_size() const noexcept { return p2_?p2_->owned:mesh_->owned_nodes; }
    std::size_t cell_count() const noexcept { return mesh_->cells2.size(); }
    std::size_t boundary_count() const noexcept { return mesh_->edges.size(); }
    const Point& point(std::size_t local) const noexcept {
        return p2_?p2_->points[local]:mesh_->nodes[local].position;
    }
    const std::vector<int>& boundary_tags(std::size_t local) const noexcept {
        return p2_?p2_->boundary_tags[local]:mesh_->node_boundary_tags[local];
    }
    GlobalId algebra_id(std::size_t local) const noexcept {
        return p2_?p2_->algebra_ids[local]:mesh_->algebra_ids[local];
    }
    ScalarDofView cell_dofs(std::size_t cell) const noexcept {
        if(p2_) return {p2_->cells[cell].data(),p2_->cells[cell].size()};
        return {mesh_->cells2[cell].nodes.data(),static_cast<std::size_t>(mesh_->cells2[cell].vertices)};
    }
    ScalarDofView boundary_dofs(std::size_t boundary) const noexcept {
        if(p2_) return {p2_->boundaries[boundary].data(),p2_->boundaries[boundary].size()};
        return {mesh_->edges[boundary].nodes.data(),mesh_->edges[boundary].nodes.size()};
    }
    ScalarElementSpec cell_spec(std::size_t cell) const noexcept {
        return {mesh_->cells2[cell].vertices,quadratic()?2:1};
    }
private:
    const MeshPartition* mesh_;
    const ScalarP2Space* p2_=nullptr;
};
} // namespace eonsim
