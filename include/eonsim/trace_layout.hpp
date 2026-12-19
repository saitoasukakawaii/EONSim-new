#pragma once
#include "eonsim/mesh.hpp"
#include "eonsim/linear_system.hpp"
#include "eonsim/weighted_constraint.hpp"
namespace eonsim {
struct WeightedTraceLayout {
    AlgebraLayout algebra;
    int components=1;
    std::vector<WeightedConstraint<PetscInt>> slots;
    std::vector<double> expand(const std::vector<double>& q) const;
};
/** Collective numbering for a scalar or Cartesian vector trace. Prescribed data
 * are physical node-major values, valid on ghosts too. A prescribed slave must
 * agree with fully prescribed donor data; free donors cannot be constrained by
 * an unrelated slave boundary value. H is supplied by the checked mesh partition.
 */
WeightedTraceLayout make_weighted_trace_layout(MPI_Comm,const MeshPartition&,int components,
    const std::vector<unsigned char>& prescribed,const std::vector<double>& values);
struct WeightedElement {
    std::vector<PetscInt> indices;
    std::vector<double> matrix,load;
};
/// Exact T^T K T and T^T(f-K*l), with duplicate donors combined once per element.
WeightedElement project_trace_element(const std::vector<WeightedConstraint<PetscInt>>&,
    const std::vector<double>& stiffness,const std::vector<double>& load);
}
