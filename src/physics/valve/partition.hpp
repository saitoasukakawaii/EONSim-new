#pragma once

#include "eonsim/valve/model.hpp"
#include <algorithm>
#include <stdexcept>
#include <utility>

namespace eonsim::valve {

struct Partition {
    Anatomy local;
    std::vector<int> global_node; // Local volume node -> global node.
    std::vector<int> fluid_id;    // Local fluid Tet4 -> global Tet4, for IB tie breaks.
    std::vector<int> owner;       // Global volume node -> rank, including the outer wall.
};

/// Partition the generated volume into nonoverlapping angular slabs.
/// Store the owned cells and their nodes, all owned nodes and all annular
/// anchors. Shell patches remain replicated for contact and host searches.
/// Only the initialization step constructs a temporary complete volume.
inline Partition partition(const Parameters& p,int rank,int ranks) {
    if (rank<0 || rank>=ranks || ranks>p.sectors)
        throw std::invalid_argument("valve: need one or more sectors per rank");
    auto full=anatomy(p);
    Partition part;
    auto& m=part.local;
    m.stride=full.stride;
    m.outer=full.outer;
    m.leaf=std::move(full.leaf);
    m.faces=std::move(full.faces);
    m.label=std::move(full.label);
    m.tips=std::move(full.tips);
    m.seam=std::move(full.seam);

    const int n=p.sectors;
    const auto slab=[=](int sector) { return sector*ranks/n; };
    // Sector of the radial ray through g. The axis belongs to all slabs,
    // so distribute its nodes by axial layer instead of angular index.
    const auto ray=[&](int g) {
        if (g>=full.nf) return (g-full.nf)%n;
        const int j=g%full.stride;
        return j==0 ? -1 : (j-1)%n;
    };
    std::vector<int> index(full.grid.size(),-1);
    for (int g=0;g<static_cast<int>(full.grid.size());++g) {
        const int i=ray(g);
        const int owner=i<0 ? (g/full.stride)%ranks : slab(i);
        part.owner.push_back(owner);
        if (owner==rank) index[g]=0;
    }
    // All four vertices belong to the two bounding rays (or the axis).
    // The closing interval [n-1,0] belongs to the last slab.
    const auto take=[&](const Tet& t) {
        int lo=n,hi=-1;
        for (int g:t) {
            const int i=ray(g);
            if (i<0) continue;
            lo=std::min(lo,i);
            hi=std::max(hi,i);
        }
        const bool wrap=lo==0 && hi==n-1;
        if (!wrap && hi-lo!=1) throw std::logic_error("valve: invalid angular cell");
        if (slab(wrap ? hi : lo)!=rank) return false;
        for (int g:t) index[g]=0;
        return true;
    };
    for (int k=0;k<static_cast<int>(full.fluid.size());++k) {
        if (!take(full.fluid[k])) continue;
        m.fluid.push_back(full.fluid[k]);
        part.fluid_id.push_back(k);
    }
    for (const auto& t:full.wall) if (take(t)) m.wall.push_back(t);
    for (const auto& a:m.seam) if (a.left>=0) index[a.left]=index[a.right]=0;

    // Global order keeps fluid nodes as a contiguous prefix. Relabel both
    // sides of each attachment even if its interpolation weight is zero.
    for (int g=0;g<static_cast<int>(index.size());++g) if (index[g]>=0) {
        index[g]=static_cast<int>(m.grid.size());
        part.global_node.push_back(g);
        m.grid.push_back(full.grid[g]);
        m.tags.push_back({full.end(g),full.boundary(g),full.inlet(g)});
        if (g<full.nf) ++m.nf;
    }
    for (auto* cells:{&m.fluid,&m.wall})
        for (auto& t:*cells) for (int& i:t) i=index[i];
    for (auto& a:m.seam) if (a.left>=0) {
        a.left=index[a.left];
        a.right=index[a.right];
    }
    return part;
}

} // namespace eonsim::valve
