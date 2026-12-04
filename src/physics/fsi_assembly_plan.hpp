#pragma once
#include "eonsim/reduced_layout.hpp"
#include "eonsim/fsi_coupling_pattern.hpp"
#include <cstdint>

namespace eonsim::fsi_detail {
struct FsiCellAssembly {
    FsiCellComponents active;
    std::size_t offset,coo_begin,coo_end;
    bool compact_aij=true;
};

enum class FsiBatchFailure { none,worker,insert,worker_fatal,insert_fatal };

// Fixed local contribution order. Time-dependent trace weights are intentionally
// represented by a mask and supplied afresh on every attempt, including retries.
struct FsiAssemblyPlan {
    std::vector<FsiCellAssembly> cells;
    std::vector<PetscInt> rows,columns;
    std::vector<unsigned char> mesh_trace;
    std::vector<std::uint16_t> tangent_slots;
    std::vector<std::uint32_t> value_slots;
    std::vector<std::size_t> interface_cells;
    std::size_t coo_entries=0,coo_contributions=0,residual_entries=0;

    FsiAssemblyPlan(const MeshPartition& mesh,const ReducedLayout& reduced,const FsiDomains* domains,
                    bool coo,FsiCouplingPattern blocks,std::vector<PetscInt>& coo_rows,std::vector<PetscInt>& coo_columns,
                    std::vector<PetscInt>* residual_rows);
};

} // namespace eonsim::fsi_detail
