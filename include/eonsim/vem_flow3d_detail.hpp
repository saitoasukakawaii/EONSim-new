#pragma once
#include "eonsim/vem_flow3d.hpp"

namespace eonsim::flow3d::detail {
/// Shared trace numbering for steady and transient quadratic flow.
/// Negative base marks boundary nodes. pressures counts free velocity rows.
using Edge=std::pair<int,int>;
Face key(Face f);
struct Side { Face loop; int id,owner; bool shared=false; };
struct Topology {
    std::map<Face,Side> sides;
    std::map<Edge,int> midpoints;
    std::vector<int> base;
    int pressures=0;
};

Topology topology(const Mesh& mesh);

/// Signed outward swept volume. Also rejects in-step collapse of a cell.
double swept(const Element& old,const Element& now);
} // namespace eonsim::flow3d::detail
