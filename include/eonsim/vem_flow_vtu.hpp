#pragma once
#include "eonsim/vem_flow.hpp"
#include <filesystem>

namespace eonsim::vem_flow {
/// Write one ASCII VTU with shared edge midpoints and vertex/midpoint velocity.
/// Each polygon stores the P1 pressure mean, physical gradient and L2 norm
/// of the virtual velocity divergence. Throws on inconsistent data or I/O errors.
void write_vtu(const std::filesystem::path& path,const Problem& problem,const Result& result);
} // namespace eonsim::vem_flow
