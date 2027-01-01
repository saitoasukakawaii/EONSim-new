#pragma once
#include "eonsim/vem_flow.hpp"
#include <filesystem>

namespace eonsim::vem_flow {
/// Read a single fixed-mesh case. All exterior velocity traces must be prescribed.
Problem read_case(const std::filesystem::path& path);

/// Serial PETSc solve of a pressure-gauged Newton system. Requires initialized
/// real-double PETSc. Throws on KSP failure or unacceptable true residual.
Vector petsc_solve(std::size_t size,const std::vector<Triplet>& entries,const Vector& rhs);
} // namespace eonsim::vem_flow
