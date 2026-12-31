#pragma once
#include "eonsim/mesh.hpp"
#include <limits>
#include <stdexcept>

namespace eonsim::scalar_detail {
/// Accept a positive physical tag or an unambiguous surface name (dimension 2).
inline int resolve_boundary(const MeshPartition& mesh,const std::string& name) {
    if(!name.empty()&&name.find_first_not_of("0123456789")==std::string::npos) {
        const auto value=std::stoll(name);
        if(value>0&&value<=std::numeric_limits<int>::max())return static_cast<int>(value);
    }
    int result=0;
    for(const auto& entry:mesh.physical_names)if(entry.first.first==2&&entry.second==name) {
        if(result)throw std::runtime_error("Ambiguous scalar 3D boundary name: "+name);
        result=entry.first.second;
    }
    if(!result)throw std::runtime_error("Unknown scalar 3D boundary: "+name);
    return result;
}
} // namespace eonsim::scalar_detail
