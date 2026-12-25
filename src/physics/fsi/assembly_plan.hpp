#pragma once
#include "eonsim/reduced_layout.hpp"
#include "eonsim/fsi_coupling_pattern.hpp"
#include <cstdint>

namespace eonsim::fsi_detail {
/// FSI layouts have a contiguous owned prefix and a sorted ghost suffix.
PetscInt fsi_local_index(const AlgebraLayout& algebra,PetscInt global);

struct FsiCellAssembly {
    FsiCellComponents active;
    std::size_t offset,coo_begin,coo_end;
    bool compact_aij=true;
    bool has_mesh_trace=false; ///< Topological mask only. The actual time factor changes on retry.
    std::size_t residual_begin=0,residual_end=0;
};

// Fixed local contribution order. Time-dependent trace weights are intentionally
// represented by a mask and supplied afresh on every attempt, including retries.
struct FsiAssemblyPlan {
    std::vector<FsiCellAssembly> cells;
    std::vector<PetscInt> rows,columns;
    std::vector<unsigned char> mesh_trace;
    std::vector<std::uint16_t> tangent_slots;
    std::vector<std::uint32_t> value_slots;
    // One contiguous segment of a physical tangent row. No segment spans
    // a discarded column, a reduced alias, or a change in the ALE time map.
    struct Run {
        std::uint32_t target;
        std::uint16_t source;
        std::uint8_t length,trace;
    };
    std::vector<Run> runs;
    bool run_scatter=false,packed_cells=false,direct_batch=false;
    void coalesce_runs();
    // Called once before the first element evaluation. A former row run can
    // straddle several physical fields in the new COO numbering.
    void route_leaves(const std::vector<std::uint32_t>& destination);
    bool weighted=false;
    std::vector<ReducedSlot> maps; ///< Unit-time primal/dual stencils, physical slot order.
    std::vector<PetscInt> test_rows;
    std::vector<std::size_t> test_offsets;
    std::vector<double> test_weights,tangent_weights;
    std::vector<std::size_t> interface_cells;
    std::size_t coo_entries=0,coo_contributions=0,residual_entries=0,cell_residual_entries=0;

    FsiAssemblyPlan(const MeshPartition& mesh,const ReducedLayout& reduced,const FsiDomains* domains,
                    bool coo,FsiCouplingPattern blocks,std::vector<PetscInt>& coo_rows,std::vector<PetscInt>& coo_columns,
                    std::vector<PetscInt>* residual_rows,bool use_runs=true);
private:
    void prepare_runs(const MeshPartition& mesh,const ReducedLayout& reduced,FsiCouplingPattern blocks,
                      std::vector<PetscInt>& coo_rows,std::vector<PetscInt>& coo_columns);
};

} // namespace eonsim::fsi_detail
