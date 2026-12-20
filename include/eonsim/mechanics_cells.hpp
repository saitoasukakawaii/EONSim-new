#pragma once
/** @file Compile-time cell batches for the locally owned volumes of a partition.
 * Classification runs during geometry setup. Each batch is contiguous and all
 * inner loop sizes are static. Original indices identify material and history
 * even if input cells of different types are interleaved. No collective calls. */
#include "eonsim/volume_fe.hpp"
#include <vector>

namespace eonsim {
template<template<class> class Geometry=VolumeGeometry>
class MechanicsCells {
    template<class T> struct Cell {
        std::size_t source;
        std::array<LocalId,T::nodes> nodes;
        Geometry<T> geometry;
    };
    std::vector<Cell<Tet4Topology>> tetra_;
    std::vector<Cell<Pyramid5Topology>> pyramids_;
    std::vector<Cell<Prism6Topology>> prisms_;
    std::vector<Cell<Hex8Topology>> bricks_;

    template<class T,class Source,class Prepare>
    static void add(std::vector<Cell<T>>& batch,std::size_t e,const MeshPartition& mesh,
                    const Source& source,Prepare& make) {
        std::array<LocalId,T::nodes> nodes;
        std::array<Point,T::nodes> xyz;
        for(int a=0;a<T::nodes;++a) {
            nodes[a]=source.nodes[a];
            xyz[a]=mesh.nodes.at(nodes[a]).position;
        }
        batch.push_back({e,nodes,make(T{},xyz)});
    }
public:
    template<class Prepare> void prepare(const MeshPartition& mesh,Prepare make) {
        tetra_.clear();pyramids_.clear();prisms_.clear();bricks_.clear();
        if(mesh.topological_dimension!=3)throw std::runtime_error("Expected a volume mesh");
        if(!mesh.general3d) {
            tetra_.reserve(mesh.cells.size());
            for(std::size_t e=0;e<mesh.cells.size();++e)add(tetra_,e,mesh,mesh.cells[e],make);
            return;
        }
        std::array<std::size_t,9> count{};
        for(const auto& c:mesh.cells3) {
            if(c.vertices!=4 && c.vertices!=5 && c.vertices!=6 && c.vertices!=8)
                throw std::runtime_error("Unsupported volume topology, expected Tet4, Pyramid5, Prism6 or Hex8");
            ++count[c.vertices];
        }
        tetra_.reserve(count[4]);pyramids_.reserve(count[5]);prisms_.reserve(count[6]);bricks_.reserve(count[8]);
        for(std::size_t e=0;e<mesh.cells3.size();++e) {
            const auto& c=mesh.cells3[e];
            switch(c.vertices) {
            case 4:add(tetra_,e,mesh,c,make);break;
            case 5:add(pyramids_,e,mesh,c,make);break;
            case 6:add(prisms_,e,mesh,c,make);break;
            case 8:add(bricks_,e,mesh,c,make);break;
            }
        }
    }
    void prepare(const MeshPartition& mesh) {
        prepare(mesh,[](auto t,const auto& xyz){return make_volume_geometry<decltype(t)>(xyz);});
    }
    std::size_t size() const noexcept { return tetra_.size()+pyramids_.size()+prisms_.size()+bricks_.size(); }
    /// Immutable, topology-homogeneous ranges in the same order as visit().
    /// The ranges and their entries remain valid until the next prepare().
    template<class Action> void visit_batches(Action&& action) const {
        action(Tet4Topology{},tetra_);
        action(Pyramid5Topology{},pyramids_);
        action(Prism6Topology{},prisms_);
        action(Hex8Topology{},bricks_);
    }
    template<class Action> void visit(Action&& action) const {
        visit_batches([&](auto tag,const auto& batch) {
            for(const auto& c:batch)action(decltype(tag){},c.source,c.nodes,c.geometry);
        });
    }
};
} // namespace eonsim
