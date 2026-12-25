#pragma once
/** A report of the actual prepared native discretization, not a second solver. */
#include "eonsim/mesh.hpp"
#include <mpi.h>

namespace eonsim {
struct PlannedField {
    std::string name,basis;
    int components=1;
    GlobalId owned_dofs=0;
    bool native_volume_basis=false; ///< Describe only the first-order shapes present across ranks.
};
struct ProblemPlan {
    std::string model,native_entry,operator_kind="assembled",preconditioner;
    std::string gauge="none",time_scheme="steady",restart_signature;
    std::vector<PlannedField> fields;
    GlobalId owned_constraints=0,owned_graph_entries=0;
    GlobalId fluid_domains=0,closed_fluid_domains=0; ///< Global counts for standalone 3D flow.
    bool restart_supported=false;
    int stages_evaluated=0;
    double evaluation_time=0;
    double relative_tolerance=0,absolute_tolerance=0;
    std::filesystem::path output;
    std::vector<double> events;
};
/// Collective. Reduces counts only, never field values or complete sparse graphs.
/// Emits one versioned JSON line on rank zero after the native preparation passed.
void emit_problem_plan(MPI_Comm,const MeshPartition&,const ProblemPlan&);
} // namespace eonsim
