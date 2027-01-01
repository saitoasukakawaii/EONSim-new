#pragma once
#include "eonsim/vem_mesh.hpp"
#include <yaml-cpp/yaml.h>
#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>
#include <string>

namespace eonsim::vem_yaml {
inline void row_size(const YAML::Node& row,std::size_t n,const char* field) {
    if(!row.IsSequence()||row.size()!=n)
        throw std::runtime_error(std::string("Invalid VEM ")+field+" row, expected "+std::to_string(n)+" entries");
}

inline double number(const YAML::Node& node) {
    const double x=node.as<double>();
    if(!std::isfinite(x))throw std::runtime_error("Non-finite VEM input");
    return x;
}

inline std::size_t index(const YAML::Node& node,std::size_t size) {
    const auto i=node.as<long long>();
    if(i<0||static_cast<std::size_t>(i)>=size)throw std::runtime_error("VEM index out of bounds");
    return static_cast<std::size_t>(i);
}

inline void validate_keys(const YAML::Node& root,std::set<std::string> allowed) {
    if(!root.IsMap())throw std::runtime_error("Expected a VEM mapping");
    for(const auto& kv:root) {
        const auto name=kv.first.as<std::string>();
        if(!allowed.erase(name))throw std::runtime_error("Unknown or duplicate VEM key: "+name);
    }
}

inline VemMesh polygon_mesh(const YAML::Node& root) {
    for(const char* key:{"points","cells"})
        if(!root[key].IsSequence())throw std::runtime_error(std::string("Expected VEM sequence: ")+key);
    VemMesh mesh;
    for(const auto& row:root["points"]) {
        row_size(row,2,"points");
        mesh.points.push_back({number(row[0]),number(row[1])});
    }
    const auto n=mesh.points.size();
    for(const auto& row:root["cells"]) {
        if(!row.IsSequence()||row.size()<3)throw std::runtime_error("Expected VEM polygon connectivity");
        auto& cell=mesh.cells.emplace_back();
        for(const auto& id:row)cell.push_back(index(id,n));
    }
    return mesh;
}
} // namespace eonsim::vem_yaml
