#pragma once
#include "eonsim/linear_system.hpp"
#include "eonsim/scalar_hex_space.hpp"
namespace eonsim {
/// Preserve offline Qp identities; exchange ownership counts and requested
/// ghost identities with their owners, never a globally replicated field.
AlgebraLayout make_scalar_hex_layout(MPI_Comm,const MeshPartition&,const ScalarHexSpace&);
}
