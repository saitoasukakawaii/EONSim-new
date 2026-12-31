#pragma once
/** @file
 * @brief Physical equation dependencies shared by the FSI AIJ and COO graphs.
 */
#include "eonsim/discretization.hpp"

namespace eonsim {
/** A dense physical-component rectangle, repeated over the cell's active nodes.
 * The test and trial maps are applied independently after this dependency mask.
 * These are structural dependencies, never zeros sampled from a Newton state.
 */
struct FsiCouplingBlock {
    int row_first,row_count,column_first,column_count;
};
inline constexpr std::array<FsiCouplingBlock,5> fsi_coupling_blocks{{
    {0,AleComponents::mesh_offset,0,AleComponents::components},
    {AleComponents::mesh_offset,1,AleComponents::mesh_offset,1},
    {AleComponents::mesh_offset+1,1,AleComponents::mesh_offset+1,1},
    {AleComponents::mesh_offset+2,1,AleComponents::mesh_offset+2,1},
    {AleComponents::structure_offset,Space3::dimension,
     AleComponents::structure_offset,Space3::dimension}
}};

/** Frozen-geometry physics preconditioner. Fluid u/p, structural elasticity,
 * mesh extension and the shared velocity trace remain coupled. The fluid-row
 * ALE-column derivatives are omitted from P only; exact Jv keeps them. Port
 * face derivatives are added separately and remain present in either graph.
 */
inline constexpr std::array<FsiCouplingBlock,5> fsi_reduced_pc_blocks{{
    {0,AleComponents::mesh_offset,0,AleComponents::mesh_offset},
    {AleComponents::mesh_offset,1,AleComponents::mesh_offset,1},
    {AleComponents::mesh_offset+1,1,AleComponents::mesh_offset+1,1},
    {AleComponents::mesh_offset+2,1,AleComponents::mesh_offset+2,1},
    {AleComponents::structure_offset,Space3::dimension,
     AleComponents::structure_offset,Space3::dimension}
}};

inline constexpr FsiCouplingBlock fsi_mesh_elasticity_block{
    AleComponents::mesh_offset,Space3::dimension,AleComponents::mesh_offset,Space3::dimension
};
inline constexpr std::array<FsiCouplingBlock,3> fsi_mesh_elasticity_blocks{{
    fsi_coupling_blocks.front(),fsi_mesh_elasticity_block,fsi_coupling_blocks.back()
}};
inline constexpr std::array<FsiCouplingBlock,3> fsi_mesh_elasticity_pc_blocks{{
    fsi_reduced_pc_blocks.front(),fsi_mesh_elasticity_block,fsi_reduced_pc_blocks.back()
}};

struct FsiCouplingPattern {
    const FsiCouplingBlock* first;
    std::size_t count;
    constexpr const FsiCouplingBlock* begin() const noexcept {return first;}
    constexpr const FsiCouplingBlock* end() const noexcept {return first+count;}
};
constexpr FsiCouplingPattern fsi_blocks(bool reduced_pc,bool coupled_mesh=false) noexcept {
    if(coupled_mesh) {
        const auto& blocks=reduced_pc?fsi_mesh_elasticity_pc_blocks:fsi_mesh_elasticity_blocks;
        return {blocks.data(),blocks.size()};
    }
    const auto& blocks=reduced_pc?fsi_reduced_pc_blocks:fsi_coupling_blocks;
    return {blocks.data(),blocks.size()};
}

constexpr bool fsi_cell_coupling(int row,int column,FsiCouplingPattern blocks) noexcept {
    for(const auto& block:blocks)
        if(row>=block.row_first&&row<block.row_first+block.row_count&&
           column>=block.column_first&&column<block.column_first+block.column_count)
            return true;
    return false;
}
constexpr bool fsi_cell_coupling(int row,int column,bool reduced_pc=false,bool coupled_mesh=false) noexcept {
    return fsi_cell_coupling(row,column,fsi_blocks(reduced_pc,coupled_mesh));
}
} // namespace eonsim
