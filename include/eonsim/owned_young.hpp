#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace eonsim {
/// A physical Young modulus on an owned solid Tet4 cell. ID is the stable
/// JOINED mesh ID, not a rank-local row number or a raw input Gmsh ID.
struct OwnedYoungCell {
    std::int64_t cell_id;
    double young;
};
/// Bind a complete rank-local material field to the caller's solid-cell order.
/// No MPI, no global table and no fallback for an omitted solid cell.
/// Caller supplies owned (not ghost) solid IDs from a valid MeshPartition.
/// Empty fields are valid only for ranks that own no solid cells.
inline std::vector<double> bind_owned_young(const std::vector<std::int64_t>& solid_ids,
                                           const std::vector<OwnedYoungCell>& field){
    if(solid_ids.size()!=field.size())
        throw std::invalid_argument("Owned Young field must cover exactly the local solid cells");
    auto sorted=field;
    std::sort(sorted.begin(),sorted.end(),[](const auto& a,const auto& b){return a.cell_id<b.cell_id;});
    for(std::size_t i=0;i<sorted.size();++i){
        if(sorted[i].cell_id<0||!(sorted[i].young>0.)||!std::isfinite(sorted[i].young)||
           (i&&sorted[i-1].cell_id==sorted[i].cell_id))
            throw std::invalid_argument("Invalid or duplicate owned Young field entry");
    }
    std::vector<double> out;out.reserve(solid_ids.size());
    std::vector<bool> used(sorted.size());
    for(auto id:solid_ids){
        const auto it=std::lower_bound(sorted.begin(),sorted.end(),id,[](const auto& a,std::int64_t b){return a.cell_id<b;});
        if(it==sorted.end()||it->cell_id!=id)
            throw std::invalid_argument("Owned Young field references a missing, non-solid or nonowned cell");
        const auto index=static_cast<std::size_t>(it-sorted.begin());
        if(used[index])throw std::invalid_argument("Duplicate owned solid cell ID in mesh");
        used[index]=true;out.push_back(it->young);
    }
    return out;
}
} // namespace eonsim
