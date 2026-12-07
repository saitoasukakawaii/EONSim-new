#pragma once
/** @file Distributed algebraic support of actual forms and expanded constraints. */
#include "eonsim/linear_system.hpp"

namespace eonsim {

/** One locally integrated form block in independent global algebra numbering.
 * Rows and columns are separate: test projection and trial expansion need not
 * coincide. Expand fixed multipoint constraints before supplying their support.
 * Repeated IDs are permitted and retained in the optional COO insertion order.
 * This describes actual coupling, not mesh adjacency or a physics expression.
 */
struct FormSupport {
    std::vector<PetscInt> rows,columns;
};

struct FormGraph {
    std::vector<PetscInt> row_offsets,row_columns; ///< Sorted unique CSR of owned rows, including remote contributions.
    std::vector<PetscInt> diagonal,off_diagonal; ///< Exact AIJ counts for the given ownership intervals.
    std::vector<PetscInt> coo_rows,coo_columns; ///< Optional local insertion order; duplicates are intentional.
    std::vector<std::size_t> coo_form_offsets; ///< One offset per input form plus its end; owned zero diagonals follow.
};

/** Collectively derive a graph from the current forms/constraint support.
 * layout ownership must be rank-contiguous; its other metadata is unchanged.
 * Form pairs are routed only to the owner of their row with MPI_Alltoallv; no
 * rank gathers the complete global graph. Empty ranks and remote-only row
 * contributions are valid. Every owned diagonal is reserved for constraints.
 * With include_coo, each block retains row-major rows x columns order followed
 * by one zero-valued diagonal entry per owned row. Rebuild after support, space,
 * partition or numbering changes; coefficients alone do not invalidate it.
 * Input errors are propagated before the next collective on every rank.
 */
FormGraph build_form_graph(MPI_Comm comm,const AlgebraLayout& layout,
                           const std::vector<FormSupport>& forms,bool include_coo=false);

} // namespace eonsim
